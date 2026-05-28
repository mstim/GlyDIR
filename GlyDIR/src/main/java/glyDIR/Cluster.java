package glyDIR;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.stream.Collectors;

import glyDIR.GlyDIRMain.Edge;

public class Cluster 
{
	List<Hill> hills;
	List<Double> masses;
	List<Double> errs;
	HashMap<String, Double> corrs;
	double minMzWindow; 
	double maxMzWindow;
	
	public Cluster(List<Edge> edges, List<Hill> hills)
	{
		HashSet<Integer> inds = new HashSet<Integer>();
		corrs = new HashMap<String, Double>();
		
		for(Edge e : edges)
		{
			int min = Math.min(e.i, e.j);
			int max = Math.max(e.i, e.j);
			String key = min + "." + max;
			
			if (!corrs.containsKey(key))
				corrs.put(key, e.corr);
			
			inds.add(e.i);
			inds.add(e.j);
		}

		this.hills = new ArrayList<Hill>(inds.stream().map(a -> hills.get(a)).collect(Collectors.toList()));
		this.hills.sort(Comparator.comparingDouble(i -> i.getMZ()));
		
		masses = new ArrayList<Double>();
		errs = new ArrayList<Double>();
		
		minMzWindow = hills.get(0).minMzWindow();
		maxMzWindow = hills.get(0).maxMzWindow();
		
		for (Hill h : this.hills)
		{
			masses.add(h.getMZ());
			errs.add(h.getError());
		}

	}
	
	public ArrayList<IsotopicPattern> deconvolve()
	{
		ArrayList<Integer> inds = new ArrayList<Integer>();		
		for (int i = 0; i < hills.size(); i++) inds.add(i); 
		
		ArrayList<IsotopicPattern> patterns = new ArrayList<IsotopicPattern>();
		
		while (!inds.isEmpty())
		{
			// find possible isotopic pattern
			IsotopicPatternInds p = getBestPattern(inds);
			
			if (p == null)
				break;
			
			// convert pattern indices to a hill list
			ArrayList<Hill> hp = new ArrayList<Hill>(p.inds.stream().map(i -> hills.get(i)).collect(Collectors.toList()));
			
			IsotopicPattern ip = new IsotopicPattern(hp, p.z, p.averagineCorr, p.offset, p.mostAbundantNbr,  p.minMzWindow, p.maxMzWindow);
			patterns.add(ip); 
			
			// find which indices remain and continue the loop
			inds.removeAll(p.inds);		
		}

		return patterns;
	}
	
	public IsotopicPatternInds getBestPattern(ArrayList<Integer> inds) 
	{
		if (inds.isEmpty()) return null;
		
		ArrayList<Integer> sorted = new ArrayList<Integer>();
		sorted.addAll(inds);
		
		// gets a list of indices corresponding to the hills in ascending m/z order
		sorted.sort(Comparator.comparingDouble(i -> hills.get(i).getMZ()));
		 
		ArrayList<IsotopicPatternInds> patterns = new ArrayList<IsotopicPatternInds>();
		int minCharge = 1;
		int maxCharge = 12; // FIXME make a parameters class that has these
		
		for (int z = minCharge; z < maxCharge; z++)
		{
			ArrayList<Integer> seeds = new ArrayList<Integer>();
			
			seeds.addAll(sorted);
			seeds.sort(Comparator.comparingDouble(i -> hills.get(i).getTotalIntensity()));
			
			int maxSeeds = 100;
			if (seeds.size() > maxSeeds)
				seeds.subList(0, maxSeeds);
			
			for (Integer seed : seeds)
			{
				IsotopicPatternInds p = extendSeed(seed, sorted, z);
				if (p != null)
					patterns.add(p);
			}
		}
		
		if (patterns.isEmpty())
			return null;
		
		int maxLength = -1;
		int maxidx = -1;
		// identify the longest pattern and save it
		for (int i = 0; i < patterns.size(); i++)
		{
			int len = patterns.get(i).inds.size();
			if (len > maxLength)
			{
				maxLength = len;
				maxidx = i;
			}
		}
		
		return patterns.get(maxidx);
	}
	
	public IsotopicPatternInds extendSeed(int seed, ArrayList<Integer> sorted, int z)
	{
		ArrayList<Integer> evalUp = extend(seed, sorted, z, 1);
		List<Integer> results = extend(seed, sorted, z, -1);
		
		if (results.isEmpty() && evalUp.isEmpty())
			return null;
		
		Collections.reverse(results);
		int seedIdx = results.size();
		results.add(seed);
		results.addAll(evalUp);
		
		// based on these results, check for local minima

		// map the results hill list to the "apex" of each hill
		ArrayList<Double> apexes = new ArrayList<Double>(results.stream().map(a -> hills.get(a).apexInt()).collect(Collectors.toList()));
		// find minima in the apexes list
		ArrayList<Integer> minimaIdx = findLocalMinima(apexes);
		
		if(minimaIdx.indexOf(seedIdx) >= 0 && !(seedIdx == 0 || seedIdx >= results.size() - 1))
			return null;
		
		if (!minimaIdx.isEmpty())
		{
			Collections.sort(minimaIdx);
			// find the local minima nearest our starting seed
			int lower = 0;
			for (int i = 0; i < minimaIdx.size(); i++) 
			{
				if (minimaIdx.get(i) < seedIdx) 		
					lower = minimaIdx.get(i);
			}
			
			int upper = seedIdx;
			for (int i = 0; i < minimaIdx.size(); i++)
			{
				if (minimaIdx.get(i) > seedIdx)
				{
					upper = minimaIdx.get(i);
					break;
				}
					
			}
			
			//int upper = minimaIdx.stream().filter(a -> a > seedIdx).findFirst().get() + 1;
			
			results = results.subList(lower, upper);
		}
		
		// check against averagines
		// val avgIsotopeDistr = Peptide.averagine((masses(seed)-Constants.PROTON_WEIGHT)*z).getIsotopeDistribution()
		// get an average distribution for the masses at this seed and charge state z
		
		// val alignment = params.adv.deisoAveragineStrategy(cleanProfile, avgIsotopeDistr, params)
		// check alignment overlap of this seed with the averagine
		
		// FIXME
		
		return new IsotopicPatternInds(results, 0, 0, 
									z, 0, seed, minMzWindow, maxMzWindow);		// FIXME offset, abundantNbr, and averagineCorr should be defined by the averagine check
	}
	
	private ArrayList<Integer> findLocalMinima(ArrayList<Double> x) 
	{
		ArrayList<Integer> mins = new ArrayList<Integer>();
		// id all the local minima
		for (int i = 1; i < x.size() - 1; i++)
		{
			if (x.get(i) < x.get(i-1) && x.get(i) < x.get(i+1))
			{
				if (Math.min(x.subList(0, i).stream().max(Double::compare).get(), x.subList(i+1, x.size()).stream().max(Double::compare).get()) / x.get(i) >= 1.3)
				{
					mins.add(i); // only save if this is significantly below the min local maximum
				}
			}
		}
		
		return mins;
	}
	
	public ArrayList<Integer> extend(int seed, ArrayList<Integer> sorted, int z, int dir)
	{
		ArrayList<Integer> isos = new ArrayList<Integer>();
		
		// seed is pulled from the high intensity list, and corresponds to a hill index
		// sorted is in m/z order
		
		// starting with the provided seed, proceed in the direction indicated by 'dir'
		int ii = sorted.indexOf(seed) + dir;
		
		int nIso = 1;
		double m = masses.get(seed) + dir * nIso * GlyDIRMain.ISOTOPE_PATTERN_DIFF / z;
		
		ArrayList<Integer> alts = new ArrayList<Integer>();
		
		// while we haven't missed an isotopic peak, and we still have indices left to explore,	
		while (ii < sorted.size() && ii >= 0)
		{
			int i = sorted.get(ii);
			
			// 25 here is the number of std deviations away we're allowing squared (5), fix to be a regular variable
			double massErrorSq = (errs.get(seed) * errs.get(seed) + errs.get(i) * errs.get(i)) * 50.0; 
			double err2 = GlyDIRMain.SULPHUR_SHIFT * GlyDIRMain.SULPHUR_SHIFT / (z*z) + massErrorSq;
			double mdiff = masses.get(i) - m;
			
			if (mdiff * mdiff <= err2) 
			{
				alts.add(i);
				ii += dir;
			} 
			else if (dir*mdiff > 0) 
			{
				if (!alts.isEmpty())
				{
					// get the pairwise correlation between the current seed and the other hills, and take the max
					int maxidx = -1;
					double maxCorr = -1.0;
					for (int idx = 0; idx < alts.size(); idx++)
					{
						double c = corr(seed, alts.get(idx));
						if (c > maxCorr)
						{
							maxCorr = c;
							maxidx = alts.get(idx);
						}					
					}
						
					alts.clear();
					
					if (corr(seed, maxidx) >= 0.6) // "required cosine correlation between intensity profiles of hills in feature"
					{
						isos.add(maxidx);
						nIso++;
						m = masses.get(seed) + dir * nIso * GlyDIRMain.ISOTOPE_PATTERN_DIFF  / z;
					}
					else
						break;
					
				}
				else // if we've missed an isotopic peak, we're done
					break;
			} 
			else
				ii += dir;
				
		}
		
		if (!alts.isEmpty())
		{
			int maxidx = -1;
			double maxCorr = -1.0;
			for (int idx = 0; idx < alts.size(); idx++)
			{
				double c = corr(seed, alts.get(idx));
				if (c > maxCorr)
				{
					maxCorr = c;
					maxidx = alts.get(idx);
				}					
			}
				
			alts.clear();
			
			if (corr(seed, maxidx) >= 0.6) // "required cosine correlation between intensity profiles of hills in feature"
			{
				isos.add(maxidx);
				nIso++;
				m = masses.get(seed) + dir * nIso * GlyDIRMain.ISOTOPE_PATTERN_DIFF  / z;
			}
		}
		
		return isos;
	}
	
	public double corr(int i, int j)
	{
		int min = Math.min(i, j);
		int max = Math.max(i, j);
		String key = min + "." + max;
		
		if (!corrs.containsKey(key))
			corrs.put(key, deisoCorrCalc(hills.get(i), hills.get(j)));

		return corrs.get(key);
	}
	
	public double deisoCorrCalc(Hill x, Hill y)
	{
		ArrayList<Integer> ixs = x.getIndex();
		ArrayList<Integer> iys = y.getIndex();
		
		ArrayList<Double> xs = x.getIntensity();
		ArrayList<Double> ys = y.getIntensity();
		
		int ix = 0;
		int iy = 0;
		double xx = 0.0;
		double xy = 0.0;
		double yy = 0.0;
		int overlap = 0;
		
		while (ix < ixs.size() && iy < iys.size())
		{
			double wx = xs.get(ix);
			double wy = ys.get(iy);
			
			
			if (ixs.get(ix).equals(iys.get(iy))) 
			{	
				xx += wx * wx;
				xy += wx * wy;
				yy += wy * wy;
				ix += 1;
				iy += 1;
				overlap += 1;
			}
			else if (ixs.get(ix) < iys.get(iy)) 
			{
				xx += wx*wx;
				ix += 1;
			}
			else 
			{
				yy += wy*wy;
				iy += 1;
			}

		}
		
		while (ix < ixs.size())
		{
			double wx = xs.get(ix);
			xx += wx*wx;
			ix += 1;
		}
		
		while (iy < iys.size()) 
		{
			double wy = ys.get(iy);
			yy += wy*wy;
			iy += 1;
		}
		
		double denom = xx * yy;
		if (denom > 0.0) 
			return xy / Math.sqrt(denom);
		else 
			return 0.0;
	}
	
	public static class IsotopicPatternInds
	{
		List<Integer> inds;
		int offset;
		int mostAbundantNbr;
		int z;
		double averagineCorr;
		int seed;
		int length;
		double minMzWindow;
		double maxMzWindow;
		
		public IsotopicPatternInds(List<Integer> inds, int offset, int mostAbundantNbr, 
									int z, double averagineCorr, int seed, 
									double minMzWindow, double maxMzWindow)
		{
			this.inds = inds;
			this.offset = offset;
			this.mostAbundantNbr = mostAbundantNbr;
			this.z = z;
			this.averagineCorr = averagineCorr;
			this.seed = seed;
			this.length = inds.size();
			this.minMzWindow = minMzWindow;
			this.maxMzWindow = maxMzWindow;
		}
	}
	
}
