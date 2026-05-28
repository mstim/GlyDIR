package glyDIR;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.sql.Connection;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.sql.Statement;
import java.util.*;
import java.util.concurrent.CountDownLatch;

import org.apache.commons.math3.stat.inference.AlternativeHypothesis;
import org.apache.commons.math3.stat.inference.BinomialTest;

import glyDIR.IonSeries.SeriesType;

public class GlycopeptideScorer extends Thread
{
	private Connection hypothesis;
	private ArrayList<PairedSpectra> ps;
	private double mass_accuracy;
	
	private int max_chemical_shifts = 2;
	private boolean include_neutral_losses = true;
	
	private String gp_column = "glycopeptide_sequence";
	private String protein_column = "protein_id";
	
	private BinomialTest binomial = new BinomialTest();
	
	private double stub_weight = 0.1; 
	private double backbone_weight = 0.5; 
	private double glycosylated_weight = 0.5; 
	private CountDownLatch latch;
	
	ArrayList<ScoredSpectra> results;
	
	private HashMap<Integer, String> proteins;
	
	public GlycopeptideScorer(Connection hypothesis, ArrayList<PairedSpectra> ps, 
								 double mass_accuracy, CountDownLatch latch)
	{
		this.hypothesis = hypothesis;
		this.ps = ps;
		this.mass_accuracy = mass_accuracy;
		this.latch = latch;
		
		proteins = new HashMap<Integer, String>();
		try {
			initProteins();
		}
		catch (SQLException e)
		{
			System.out.println("Failed to init proteins");
		}
	}
	 
	private void initProteins() throws SQLException
	{
		Statement stmt = hypothesis.createStatement();
		ResultSet names = stmt.executeQuery("SELECT * FROM Protein");

		while(names.next()) 
		{
			proteins.put(names.getInt("id"), names.getString("name"));
		}
	}
	
	public ScoredSpectra score_one(PairedSpectra pair) throws SQLException
	{
		double mass = pair.getNeutralMass();
		List<Hill> fragments = pair.getProducts();
		int maxZ = pair.getCharge();
		
		double upper = mass + mass_accuracy; 
		double lower = mass - mass_accuracy;
		
		Statement stmt = hypothesis.createStatement();
		ResultSet gps = stmt.executeQuery("SELECT * FROM Glycopeptide WHERE calculated_mass BETWEEN " + lower + " AND " + upper);
		
		ScoredSpectra savedScores = new ScoredSpectra(pair);
		
		while(gps.next())
		{
			// for each of the theoretical options in gps, get a score
			String pro = ".";
			if (proteins.containsKey(gps.getInt(protein_column)))
				pro = proteins.get(gps.getInt(protein_column));
			
			Peptide pep = new Peptide(gps.getString(gp_column), pro);
			
			// create associated decoy
			Peptide decoy = new Peptide(pep, true, true);
//			
//			if (pair.getPrecursor().minRT == 48.012627)
//				System.out.println("here");
//			
			SeriesType[] peptide_series = {SeriesType.B, SeriesType.Y};
			SeriesType[] glycan_series = {SeriesType.STUB};
			
			SearchResults res = new SearchResults(pep, decoy, fragments, mass, savedScores);
			
			res.setPeptideTarget(score_glycopeptide(pep, fragments, maxZ, mass, savedScores, peptide_series));
			res.setPeptideDecoy(score_glycopeptide(decoy, fragments, maxZ, mass, savedScores, peptide_series));
			res.setGlycanTarget(score_glycopeptide(pep, fragments, maxZ, mass, savedScores, glycan_series));
			res.setGlycanDecoy(score_glycopeptide(decoy, fragments, maxZ, mass, savedScores, glycan_series));
			
			res.scoreAll();
		}
		
		return savedScores;		
	}
	
	private MatchObject score_glycopeptide(Peptide pep, List<Hill> fragments, int maxZ, double mass, ScoredSpectra savedScores, SeriesType[] series)
	{		
		int total_frags = 0;
		int matched_frags = 0;
		
		HashMap<PeptideFragment, Hill> solution_map = new HashMap<PeptideFragment, Hill>();
		int[] n_term_fragments = new int[pep.length()];
		int[] c_term_fragments = new int[pep.length()];
		int[] core_fragments = new int[5];
		int stub_count = 0;
		int glycosylated_n_term = 0;
		int glycosylated_c_term = 0;
		int glycosylated_n_term_total = 0;
		int glycosylated_c_term_total = 0;
		
		double maxMZ = fragments.get(fragments.size() - 1).getMZ();
		
		
		for (SeriesType s : series)
		{
			PeptideFragmentGenerator fragment_generator = new PeptideFragmentGenerator(pep, new IonSeries(s.getName()), max_chemical_shifts, include_neutral_losses);
			
			while(fragment_generator.hasNext()) 
			{				
				ArrayList<PeptideFragment> frag_list = fragment_generator.next();
				for (PeptideFragment frag : frag_list) 
				{	
					total_frags++;
					
					if (frag.getMass() > (maxMZ * maxZ) - maxZ) // if this fragment is out of range of our evidence, we're done
						break;
					
					for (Hill product : fragments)
					{	
						for (int z = 1; z <= maxZ; z++)
						{
							if (Math.abs((frag.getMass()+z)/z - product.getMZ()) < mass_accuracy) 
							{
								if (! solution_map.containsKey(frag))
								{
									solution_map.put(frag, product);
									
									if (s.equals(SeriesType.B) || s.equals(SeriesType.C))
									{
										matched_frags++;
										n_term_fragments[frag.getPosition()-1] = 1;
										if(frag.isGlycosylated())
											glycosylated_n_term++;
									}
									else if (s.equals(SeriesType.Y) || s.equals(SeriesType.Z))
									{
										matched_frags++;
										c_term_fragments[frag.getPosition()-1] = 1;
										if(frag.isGlycosylated())
											glycosylated_c_term++;
									}
									else if (s.equals(SeriesType.STUB))
									{
										stub_count++;
										int pos = frag.getPosition();
										if (pos < 5)
											core_fragments[pos] = 1;
									}
							
								}
							}
							else if ((frag.getMass()+z)/z - product.getMZ() < 0)
								break; // we don't need to check smaller m/z 
						}
					}
					
					if(frag.isGlycosylated())
					{
						if (s.equals(SeriesType.B) || s.equals(SeriesType.C))
							glycosylated_n_term_total++;
						else if (s.equals(SeriesType.Y) || s.equals(SeriesType.Z))
							glycosylated_c_term_total++;
					}
						
				}
			}
		}
		
		// Matches
		MatchObject matches = new MatchObject(solution_map, total_frags, matched_frags, n_term_fragments, c_term_fragments, 
											glycosylated_n_term, glycosylated_c_term, glycosylated_n_term_total, glycosylated_c_term_total, 
											core_fragments, stub_count);
		
		return matches;
	}
	
	
	public ArrayList<ScoredSpectra> getResults()
	{
		return results;
	}

	@Override
	public void run() {
		int arbitrary = 250;
		int i = 0;
		
		results = new ArrayList<ScoredSpectra>();
		for (PairedSpectra pair : ps)
		{			
				try {
					ScoredSpectra score = score_one(pair);
					if (score.scores.size() > 0)
						results.add(score);
					if (i % arbitrary == 0)
						System.out.printf("Processed %d spectra\n", i);
				} catch (SQLException e) {
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			i++;	
		}

		latch.countDown();
	}	
}
