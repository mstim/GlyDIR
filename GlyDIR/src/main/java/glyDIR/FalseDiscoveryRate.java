package glyDIR;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.TreeMap;

import org.apache.commons.math3.distribution.GammaDistribution;

import umontreal.ssj.probdist.GammaDist;
import umontreal.ssj.probdist.NormalDist;

public class FalseDiscoveryRate 
{	
	public static void calcFDR(ArrayList<ScoredSpectra> results)
	{
		ArrayList<ScoredSpectra> scores = results;
		TDAResults res = new TDAResults(results);
		
		GammaDist gamma_gly = res.decoyGlyScore().length >= 10 ? GammaDist.getInstanceFromMLE(res.decoyGlyScore(), res.decoyGlyScore().length) : new GammaDist(1.0, 1.0);		
		NormalDist norm_gly = res.targetGlyScore().length >= 10 ? NormalDist.getInstanceFromMLE(res.targetGlyScore(), res.targetGlyScore().length) : new NormalDist(1.0, 1.0);
		double pi0_gly = (double) res.decoyGlyScore().length / (double) res.targetGlyScore().length;		
		
		
		TreeMap<Double, Double> gly_fdr = new TreeMap<Double, Double>();
		calcGlycanFDR(gly_fdr, scores, gamma_gly, norm_gly,  pi0_gly);
		
		GammaDist gamma_gp = res.decoyGPScore().length >= 10 ? GammaDist.getInstanceFromMLE(res.decoyGPScore(), res.decoyGPScore().length) : new GammaDist(1.0, 1.0);
		NormalDist norm_gp = res.targetGPScore().length >= 10 ? NormalDist.getInstanceFromMLE(res.targetGPScore(), res.targetGPScore().length) : new NormalDist(1.0, 1.0);
		double pi0_gp = (double) res.decoyGPScore().length / (double) res.targetGPScore().length;
		
		TreeMap<Double, Double> gp_fdr = new TreeMap<Double, Double>();
		calcGPFDR(gp_fdr, scores, gamma_gp, norm_gp,  pi0_gp);
				
		TreeMap<Double, Double> pep_fdr = new TreeMap<Double, Double>();
		calcPepFDR(pep_fdr, res);
		
		saveFDR(scores, pep_fdr, gly_fdr, gp_fdr);
	}
	
	private static void saveFDR(ArrayList<ScoredSpectra> scores, TreeMap<Double, Double> pep_fdr,  TreeMap<Double, Double> gly_fdr,  TreeMap<Double, Double> gp_fdr)
	{
		for (ScoredSpectra s : scores)
		{
			Score top = s.topScore();
			top.setGlyFDR(getFDR(top.getGlyScore(), gly_fdr));
			top.setGPFDR(getFDR(top.getGPScore(), gp_fdr));
			top.setPepFDR(getFDR(top.getPepScore(), pep_fdr));
		}
	}
	
	public static void calcGlycanFDR(TreeMap<Double, Double> gly_fdr, ArrayList<ScoredSpectra> scores, GammaDist gamma_gly, NormalDist norm_gly, double pi0)
	{
		// get the list of PEPs
		for (ScoredSpectra s : scores)
		{
			if (gamma_gly == null)
				gly_fdr.put(s.topScore().getGlyScore(), 0.0);
			else 
			{
				double pep = getGlycanPEP(s.topScore().getGlyScore(), gamma_gly, norm_gly, pi0);
				gly_fdr.put(s.topScore().getGlyScore(), pep);
			}
		}
		
		// sort the scores in order
		ArrayList<Double> keys = new ArrayList<Double>(gly_fdr.keySet());
		Collections.sort(keys, Collections.reverseOrder());
		
		double cumsum = 0.0;
		int index = 0;
		for (double k : keys)
		{
			index++;
			cumsum += gly_fdr.get(k);
			gly_fdr.replace(k, cumsum/index);
		}
		
		Collections.sort(keys);
		
		smoothThresholds(gly_fdr);
	}
	
	public static void calcGPFDR(TreeMap<Double, Double> gp_fdr, ArrayList<ScoredSpectra> scores, GammaDist gamma_gp, NormalDist norm_gp, double pi0)
	{
		// get the list of PEPs
		for (ScoredSpectra s : scores)
		{
			double score = s.topScore().getGPScore();
			if (gamma_gp == null)
				gp_fdr.put(score, 0.0);
			else {
				double pep = getGPPEP(score, gamma_gp, norm_gp, pi0);
				gp_fdr.put(score, pep);
			}
		}
		
		// sort the scores in order
		ArrayList<Double> keys = new ArrayList<Double>(gp_fdr.keySet());
		Collections.sort(keys, Collections.reverseOrder());
		
		double cumsum = 0.0;
		int index = 0;
		for (double k : keys)
		{
			index++;
			cumsum += gp_fdr.get(k);
			gp_fdr.replace(k, cumsum/index);
		}
		
		Collections.sort(keys);
		
		smoothThresholds(gp_fdr);
	}
	
	public static double getGPPEP(double score, GammaDist gamma_gp, NormalDist norm_gp, double pi0)
	{
		if (score == 0.0)
			return 1;
		double ggp = gamma_gp.density(score);
		double ngp = norm_gp.density(score);
		return pi0 * gamma_gp.density(score) / (pi0 * gamma_gp.density(score) + ((1-pi0) * norm_gp.density(score)));
	}
	
	public static double getGlycanPEP(double score, GammaDist gamma_gly, NormalDist norm_gly, double pi0)
	{
		return pi0 * gamma_gly.density(score) / (pi0 * gamma_gly.density(score) + ((1-pi0) * norm_gly.density(score)));
	}
	
	public static double getFDR(double x, TreeMap<Double, Double> fdr)
	{
		ArrayList<Double> keys = new ArrayList<Double>(fdr.keySet());
		Collections.sort(keys, Comparator.reverseOrder());
		
		double best = Double.POSITIVE_INFINITY;
		
		for (double k : keys)
		{
			if (k <= x)
				return fdr.get(k);
			
			best = k;
		}
		
		return fdr.get(best);
	}
	
	public static void calcPepFDR(TreeMap<Double, Double> pep_fdr, TDAResults res)
	{
		double[] targets = res.targetPepScore();
		double[] decoys = res.decoyPepScore();
		
		Arrays.sort(targets);
		Arrays.sort(decoys);
		
		int target_count = 0;
		int decoy_count = 0;
		
		int d = decoys.length-1;
		
		for(int t = targets.length - 1; t >= 0; t--)
		{
			double threshold = targets[t];
			target_count++;
			
			while(decoys[d] > threshold && d > 0)
			{
				decoy_count++;
				d--;
			}
			
			double fdr = (decoy_count) / (double)(target_count);
			
			pep_fdr.put(threshold, fdr);
		}
		
		smoothThresholds(pep_fdr);
	}
	
	private static void smoothThresholds(TreeMap<Double, Double> fdr)
	{
		double prev_score = -1.0;
		double prev_key = -1.0;
		
		ArrayList<Double> keys = new ArrayList<Double>(fdr.keySet());
		Collections.sort(keys);
		
		for (double k : keys)
		{
			if (prev_key > 0 && prev_score < fdr.get(k))
			{
				fdr.replace(k, prev_score);
			}
			
			prev_key = k;
			prev_score = fdr.get(k);
		}
	}
}
