package glyDIR;

import java.util.ArrayList;
import java.util.Collections;

/*
 * Class to store score results from spectrum matching.
 * Prints the top scoring peptide and associated data.
 */
public class ScoredSpectra implements Comparable<ScoredSpectra> 
{
	private PairedSpectra spectra;
	ArrayList<Score> scores;
	double top_score;
	boolean sorted;
	
	public ScoredSpectra(PairedSpectra pair)
	{
		spectra = pair;
		scores = new ArrayList<Score>();
		sorted = true;
	}
	
	public void saveScores(Peptide pep, double peptide_cov, double glycan_score, double bin_score, double total_score, boolean decoy_pep, boolean decoy_gly)
	{
		Score temp = new Score(pep, peptide_cov, glycan_score, bin_score,  total_score, decoy_pep, decoy_gly);
		
		scores.add(temp);
		if (total_score > top_score)
			top_score = total_score;
		
		sorted = false;
	}
	
	public Score topScore()
	{
		if (!sorted)
		{
			Collections.sort(scores);
			top_score = scores.get(0).getTotalScore();
			sorted = true;
		}
		
		return scores.get(0);
	}
	
	@Override
	public int compareTo(ScoredSpectra other) 
	{
		return Double.compare(top_score, other.top_score);
	}
	
	public String toString()
	{
		Score top = topScore();
		return spectra.getPrecursor().getApexScan() + "," + top.getPeptide().getSequence() + "," + 
			top.getPeptide().getProtein() + "," + spectra.getPrecursor().totalIntensity + "," +
			spectra.getPrecursor().neutralMass() + "," + spectra.getPrecursor().apexMz +  "," +
			spectra.getPrecursor().minRT + "," + spectra.getPrecursor().maxRT + "," + top.asCSV();
	}
	
	public String toCSV()
	{
		if (!sorted)
		{
			Collections.sort(scores);
			top_score = scores.get(0).getTotalScore();
			sorted = true;
		}
		
		int i = 0;
		String out = "";
		for(Score s : scores)
		{
			out += spectra.getPrecursor().getApexScan() + "," + s.getPeptide().getSequence() + "," + 
					s.getPeptide().getProtein() + "," +
					spectra.getPrecursor().neutralMass() + "," + spectra.getPrecursor().apexMz +  "," +
					spectra.getPrecursor().minRT + "," + spectra.getPrecursor().maxRT + "," + s.asCSV();
			i++;
			if (i > 10)
				return out;
		}
		
		return out;
	}
}
