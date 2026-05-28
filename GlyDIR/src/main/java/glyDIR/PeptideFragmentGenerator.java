package glyDIR;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.Random;
import java.util.concurrent.atomic.AtomicInteger;

import org.apache.commons.math3.util.Pair;

import glyDIR.IonSeries.SeriesType;

public class PeptideFragmentGenerator  {
	Peptide pep;
	int direction;
	int index;
	IonSeries series;
	
	int size;
	double running_mass;
	HashMap<String, AtomicInteger> amino_acid_count; 
	HashMap<String, AtomicInteger> modification_count;
	
	boolean include_neutral_loss;
	int max_chemical_shifts;
	boolean glycosylated;
	int glycan_index;
	
	GlycanComposition glycan;
	int msMask; // Monosaccharide mask, used for glycan fragmentation
	ArrayList<Monosaccharide> msList;
	double pepMass;
	
	final Composition C_TERM_DEFAULT = new Composition("OH");
	final Composition N_TERM_DEFAULT = new Composition("H");
	final int MAX_MS = 15;
	
	public PeptideFragmentGenerator(Peptide pep, IonSeries series, /* chemical_shifts,*/ int max_chemical_shifts, boolean include_neutral_loss)
	{
		this.pep = pep;
		this.series = series;
		this.direction = series.direction; 
		this.include_neutral_loss = include_neutral_loss;
		this.max_chemical_shifts = max_chemical_shifts;
		this.glycosylated = false;
		
		running_mass = 0;
		msMask = 0;
		
		size = pep.length();
		if (direction < 1)
			index = size;
		else
			index = -1;

		
		amino_acid_count = new HashMap<String, AtomicInteger>();
		modification_count = new HashMap<String, AtomicInteger>();
		
		running_mass += series.mass_shift;
		this.glycan_index = 0;
		
		
		initialize_start_terminal();
	}
	
	private void initialize_start_terminal()
	{
		if (direction > 0)
		{
			running_mass += N_TERM_DEFAULT.get_mass();
		} 
		else if (direction < 0)
		{
			running_mass += C_TERM_DEFAULT.get_mass();
		}
	}
	
	private ArrayList<PeptideFragment> next_fragment()
	{
		index += direction;
		
		Pair<AminoAcid, ArrayList<Modification>> chunk = pep.getChunks().get(index); 
		int position = direction > 0 ? index + 1 : size - index;

		AminoAcid aa = chunk.getFirst();
		ArrayList<Modification> mods = chunk.getSecond();
		
		// track modification counts
		for (Modification m : mods)
		{
			if (m.getName().equals("N-Glycosylation"))
			{
				glycosylated = true;
				glycan = pep.getGlycan();
				glycan.setPosition(position);
			}
			
			if (! modification_count.containsKey(m.getName()))
				modification_count.put(m.getName(), new AtomicInteger(0));
			
			modification_count.get(m.getName()).incrementAndGet();
		}
		
		if (! amino_acid_count.containsKey(aa.getName()))
			amino_acid_count.put(aa.getName(), new AtomicInteger(0));
		
		amino_acid_count.get(aa.getName()).incrementAndGet();
		running_mass += aa.getMass();
		
		
		PeptideFragment frag = new PeptideFragment(series, aa, modification_count, running_mass, glycosylated, null, null, null, position);
		
		ArrayList<PeptideFragment> frag_list = partial_loss(frag, position);
		
		return frag_list;
	}
	
	public ArrayList<PeptideFragment> partial_loss(PeptideFragment frag, int position)
	{
		
		// ArrayList<GlycanFragment> glycan_frags = get_glycan_frags(glycan);
		
		ArrayList<PeptideFragment> frag_list = new ArrayList<PeptideFragment>();
		
		HashMap<String, AtomicInteger> modifications = frag.getModifications();
		if (modifications.size() == 0)
			frag_list.add(frag);
		
		for (String modString : modifications.keySet())
		{
			// basically we want to know the shift size of the mod in question
			// then add the size of that shift (plus any shifts from a count > 1)
			// to our combinatoric list
			
			Modification mod = new Modification(modString);
			int count = modifications.get(modString).get();
			
			// if this mod's a glycan, build a glycan fragment list
			if (modString.equals("N-Glycosylation"))
			{
				// get the glycan from the current fragment
				if (series.type.equals(SeriesType.OXONIUM_ION))
				{
					
				}
				else if (series.type.equals(SeriesType.STUB))
				{
					frag_list.add(frag); // we've already tracked the glycan, save it and continue
				}
				else
				{
					// make a modifications list w/o the glycan
					HashMap<String, AtomicInteger> other_mods = new HashMap<String, AtomicInteger>(modifications);
					other_mods.remove(modString);
					
					double mass = running_mass + mod.getMass();
					PeptideFragment glycan_frag = new PeptideFragment(series, null /*aa*/, other_mods, mass, true, null, null, null, position);
					frag_list.addAll(partial_loss(glycan_frag, position));
				}
			}
			else
			{
				for (int i = 1; i <= count; i++)
				{
					double mass = running_mass + mod.getMass() * i;
					// TODO doesn't allow for multiple modifications atm 
					
					HashMap<String, AtomicInteger> updated_mods = new HashMap<String, AtomicInteger>();
					updated_mods.put(modString, new AtomicInteger(i));
				
					frag_list.add(new PeptideFragment(series, null /*aa*/, updated_mods, mass, glycosylated, null, null, null, position));
				}
			}
		}
		
		return frag_list;
	}
	
	private ArrayList<PeptideFragment> next_stub_fragment()
	{
		ArrayList<PeptideFragment> frags = new ArrayList<PeptideFragment>();
		if(msMask == 0 || msList == null)
		{
			glycan_index = 0;
			for (index = 0; index < pep.getChunks().size(); index++)
			{
				Pair<AminoAcid, ArrayList<Modification>> chunk = pep.getChunks().get(index); 
				int position = direction > 0 ? index + 1 : size - index;

				AminoAcid aa = chunk.getFirst();
				ArrayList<Modification> mods = chunk.getSecond();
				
				// track modification counts
				for (Modification m : mods)
				{
					if (m.getName().equals("N-Glycosylation"))
					{
						glycosylated = true;
						glycan = pep.getGlycan();
						glycan.setPosition(position);
					}
					
					if (! modification_count.containsKey(m.getName()))
						modification_count.put(m.getName(), new AtomicInteger(0));
					
					modification_count.get(m.getName()).incrementAndGet();
				}
				
				if (! amino_acid_count.containsKey(aa.getName()))
					amino_acid_count.put(aa.getName(), new AtomicInteger(0));
				
				amino_acid_count.get(aa.getName()).incrementAndGet();
				running_mass += aa.getMass(); 
			}
			
			msMask = (1 << glycan.getMSCount()); 
			msList = new ArrayList<Monosaccharide>(Arrays.asList(glycan.getMSList()));
			
			// create and return core fragments
			if(pep.isDecoyGlycan())
			{
				// reshuffle the core
				coreShuffle();
				running_mass += Math.random()*29+1; // random shift from 1-30
			}
			
			
			// create the core fragments
			for (int i = 0; i < 5; i++)
			{
				// TODO: we should also make core versions with fucosylation which geeeeenerally fragments off first but can modify the core
				Monosaccharide m = msList.get(i);
				running_mass += m.getMass();
				
				PeptideFragment frag = new PeptideFragment(series, null, modification_count, running_mass, true, null, null, null, glycan_index);
				frags.addAll(partial_loss(frag, glycan_index));
				glycan_index++;
			}
			
			msList = new ArrayList<Monosaccharide>(msList.subList(5, msList.size()));
			
		}
		
		Collections.sort(msList);
		
		ArrayList<Double> results = new ArrayList<Double>();
		findSubsets(msList, 0, new ArrayList<Monosaccharide>(), results);
		
		
		for (Double shift : results)
		{
			PeptideFragment frag = new PeptideFragment(series, null, modification_count, running_mass + shift /*+ glycanCore*/, true, null, null, null, glycan_index);
			frags.addAll(partial_loss(frag, glycan_index));
			glycan_index++;
		}
		
		index++;
		return frags;
	}
	
	private void findSubsets(ArrayList<Monosaccharide> msList, int idx, ArrayList<Monosaccharide> subset, ArrayList<Double> res)
	{
		// save the current subset
		double mass = 0.0;
		for (Monosaccharide m : subset)
		{
			mass += m.getMass();
		}
		res.add(mass);
		
		for (int i = idx; i < msList.size(); i++)
		{
			if (i > idx && msList.get(i).equals(msList.get(i-1))) 
				continue; // skip duplicates that are at the same recursion level, we'll get them later
			
			subset.add(msList.get(i));
			findSubsets(msList, i+1, subset, res);
			subset.remove(subset.size() - 1);
		}
	}
	
	private void coreShuffle()
	{
		ArrayList<Monosaccharide> core = new ArrayList<Monosaccharide>(msList.subList(0, 5));
		
		double maxDistance = 0;
		ArrayList<Monosaccharide> maxShift = new ArrayList<Monosaccharide>(msList);
		
		for (int i = 0; i < 10; i++)
		{
			Collections.shuffle(msList);
			ArrayList<Monosaccharide> shuffledCore = new ArrayList<Monosaccharide>(msList.subList(0, 5));
			
			double editDistance = coreDist(core, shuffledCore);
			if (editDistance > maxDistance)
			{
				editDistance = maxDistance;
				maxShift = new ArrayList<Monosaccharide>(msList);
			}
		}
		
		msList = maxShift;
	}
	
	private double coreDist(ArrayList<Monosaccharide> core1, ArrayList<Monosaccharide> core2)
	{
		double dist = 0.0;
		int swaps = 0;
		
		for (int i = 0; i < core1.size(); i++)
		{
			Monosaccharide m1 = core1.get(i);
			Monosaccharide m2 = core2.get(i);
			
			if (!m1.getName().equals(m2.getName()))
			{
				dist += m1.getMass()-m2.getMass();
				swaps++;
			}
		}
		
		// While we care about the ultimate mass shift, a core with more overall swaps
		// produces more varied core fragments than a core with a single large swap
		return Math.abs(dist) * swaps;
	}
	
	
	public ArrayList<Composition> chemical_shift_compositions()
	{
		ArrayList<Composition> shifts = new ArrayList<Composition>();
		
		if (include_neutral_loss)
		{
			shifts.add(ammonia_loss);
			shifts.add(water_loss);
		}
		
		for (String aa : amino_acid_count.keySet())
		{
			int count = amino_acid_count.get(aa).get();
			
//			Composition loss = chemical_shift_rules(aa);
			
		}
		
		return shifts;
	}
	
	public static Composition ammonia_loss = new Composition("-NH3");
	public static Composition water_loss = new Composition("-H2O");


	public ArrayList<PeptideFragment> next()
	{
		if (hasNext())
			if (series.type.equals(SeriesType.STUB))
				return next_stub_fragment();
			else
				return next_fragment();
		return null;
	}

	public boolean hasNext()
	{
		if (series.type.equals(SeriesType.STUB))
			return pep.getGlycan() != null && msList == null; //(index < msMask || msMask == 0);
		else if (series.type.equals(SeriesType.OXONIUM_ION))
			return pep.getGlycan() != null && index < pep.getGlycan().oxoniumCount();
		else if (direction > 0)
			return index < pep.getChunks().size() - 1;
		else
			return index > 0;
	}

}
