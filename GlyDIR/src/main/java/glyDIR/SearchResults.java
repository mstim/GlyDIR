package glyDIR;

import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;

import org.apache.commons.math3.stat.inference.AlternativeHypothesis;
import org.apache.commons.math3.stat.inference.BinomialTest;

public class SearchResults 
{
	private Peptide target;
	private Peptide decoy;
	private List<Hill> fragments;
	private double mass;
	ScoredSpectra savedScores;
	
	private MatchObject target_peptide;
	private MatchObject target_glycan;
	private MatchObject decoy_peptide;
	private MatchObject decoy_glycan;
	
	private BinomialTest binomial = new BinomialTest();
	
	private double backbone_weight = 0.5; 
	private double peptide_weight = 0.75;
	private double gp_weight = 0.95;
	private double lambda = 1.0;

	public SearchResults(Peptide target, Peptide decoy, List<Hill> fragments, double mass, ScoredSpectra savedScores)
	{
		this.target = target;
		this.decoy = decoy;
		this.fragments = fragments;
		this.mass = mass;
		this.savedScores = savedScores;
	}
	
	public void setPeptideTarget(MatchObject target_peptide)
	{
		this.target_peptide = target_peptide;
	}
	
	public void setPeptideDecoy(MatchObject decoy_peptide)
	{
		this.decoy_peptide = decoy_peptide;
	}
	
	public void setGlycanTarget(MatchObject target_glycan)
	{
		this.target_glycan = target_glycan;
	}
	
	public void setGlycanDecoy(MatchObject decoy_glycan)
	{
		this.decoy_glycan = decoy_glycan;
	}
	
	public void scoreAll()
	{
		
		double oxonium = score_oxonium(target, fragments);
		
		// score target/target
		double target_pep_score = scorePeptide(target_peptide);
		double target_gly_score = scoreGlycan(target_glycan);
		double decoy_pep_score = scorePeptide(decoy_peptide);
		double decoy_gly_score = scoreGlycan(decoy_glycan);
		
		HashMap<PeptideFragment, Hill> full_target_map = new HashMap<PeptideFragment, Hill>(target_peptide.solution_map);
		full_target_map.putAll(target_glycan.solution_map);
		// score target/target
		double tt_bin_score =  binomial_score(fragments, mass, full_target_map, target_peptide.total_frags + target_glycan.total_frags, 
												target_peptide.matched_frags + target_glycan.matched_frags) 
								* (core_coverage_score(target_glycan.core_fragments) 
								+ mean_coverage_score(target_peptide.n_term_fragments, target_peptide.c_term_fragments))
								* glycosylation_coverage(target_peptide.glycosylated_n_term, target_peptide.glycosylated_c_term, 
												  target_peptide.glycosylated_n_term_total, target_peptide.glycosylated_c_term_total);
		
		double tt_score = target_pep_score * peptide_weight + target_gly_score * (1-peptide_weight) + lambda * tt_bin_score * gp_weight + oxonium;
		
		savedScores.saveScores(target, target_pep_score, target_gly_score, tt_bin_score, tt_score, false, false);

		
		HashMap<PeptideFragment, Hill> target_decoy_map = new HashMap<PeptideFragment, Hill>(target_peptide.solution_map);
		target_decoy_map.putAll(decoy_glycan.solution_map);	
		// score target/decoy
		double td_bin_score =  binomial_score(fragments, mass, target_decoy_map, target_peptide.total_frags + decoy_glycan.total_frags, 
								target_peptide.matched_frags + decoy_glycan.matched_frags)
				* (core_coverage_score(decoy_glycan.core_fragments) 
				+ mean_coverage_score(target_peptide.n_term_fragments, target_peptide.c_term_fragments))
				* glycosylation_coverage(target_peptide.glycosylated_n_term, target_peptide.glycosylated_c_term, 
								  target_peptide.glycosylated_n_term_total, target_peptide.glycosylated_c_term_total);
		
		double td_score = target_pep_score * peptide_weight + decoy_gly_score * (1-peptide_weight) + lambda * td_bin_score * gp_weight + oxonium;
		
		savedScores.saveScores(target, target_pep_score, decoy_gly_score, td_bin_score, td_score, false, true);
		
		
		HashMap<PeptideFragment, Hill> decoy_target_map = new HashMap<PeptideFragment, Hill>(decoy_peptide.solution_map);
		decoy_target_map.putAll(target_glycan.solution_map);
		// score decoy/target
		double dt_bin_score =  binomial_score(fragments, mass, decoy_target_map, decoy_peptide.total_frags + target_glycan.total_frags, 
				decoy_peptide.matched_frags + target_glycan.matched_frags)
				* (core_coverage_score(target_glycan.core_fragments) 
				+ mean_coverage_score(decoy_peptide.n_term_fragments, decoy_peptide.c_term_fragments))
				* glycosylation_coverage(decoy_peptide.glycosylated_n_term, decoy_peptide.glycosylated_c_term, 
								  decoy_peptide.glycosylated_n_term_total, decoy_peptide.glycosylated_c_term_total);
		
		double dt_score = decoy_pep_score * peptide_weight + target_gly_score * (1-peptide_weight) + lambda * dt_bin_score * gp_weight + oxonium;
		
		savedScores.saveScores(decoy, decoy_pep_score, target_gly_score, dt_bin_score, dt_score, true, false);
		
		
		HashMap<PeptideFragment, Hill> full_decoy_map = new HashMap<PeptideFragment, Hill>(decoy_peptide.solution_map);
		full_decoy_map.putAll(decoy_glycan.solution_map);
		// score decoy/decoy
		double dd_bin_score =  binomial_score(fragments, mass, full_decoy_map, decoy_peptide.total_frags + decoy_glycan.total_frags, 
				decoy_peptide.matched_frags + decoy_glycan.matched_frags)
				* (core_coverage_score(decoy_glycan.core_fragments) 
				+ mean_coverage_score(decoy_peptide.n_term_fragments, decoy_peptide.c_term_fragments))
				* glycosylation_coverage(decoy_peptide.glycosylated_n_term, decoy_peptide.glycosylated_c_term, 
								  decoy_peptide.glycosylated_n_term_total, decoy_peptide.glycosylated_c_term_total);
		
		double dd_score = decoy_pep_score * peptide_weight + decoy_gly_score * (1-peptide_weight) + lambda * dd_bin_score * gp_weight + oxonium;
		
		savedScores.saveScores(decoy, decoy_pep_score, decoy_gly_score, dd_bin_score, dd_score, true, true);						
	}
	
	
	private double scorePeptide(MatchObject pep)
	{
		if (pep.matched_frags > 0)
		{
			double bin_score = binomial_score(fragments, mass, pep.solution_map, pep.total_frags, pep.matched_frags);
			
			double mean_cov = mean_coverage_score(pep.n_term_fragments, pep.c_term_fragments);
			double gp_cov = glycosylation_coverage(pep.glycosylated_n_term, pep.glycosylated_c_term, 
												   pep.glycosylated_n_term_total, pep.glycosylated_c_term_total);
			
			double pep_score = mean_cov * backbone_weight + gp_cov * (1-backbone_weight);
			
			double score = bin_score * pep_score;	
			return score;
		}
		
		return 0.0;
	}
	
	
	private double scoreGlycan(MatchObject pep)
	{	
		// intensity score and overall ion coverage
		double bin_score = binomial_score(fragments, mass, pep.solution_map, pep.total_frags, pep.stub_count);
		
		// core coverage
		double mean_cov = core_coverage_score(pep.core_fragments);
		
		double score = bin_score * mean_cov;
		
		if (score > 0)
			System.out.print("");
		else if (pep.stub_count > 0)
			System.out.print("");
		
		return score;
	}
	
	private double core_coverage_score(int[] core_fragments)
	{
		double score = 0.0;
		for (int i = 0; i < core_fragments.length; i++)
		{
			score += Math.log(core_fragments[i] + 1) / Math.log(2);
		}
		
		score /= core_fragments.length;
		
		return score;
	}
	
	private double score_oxonium(Peptide pep, List<Hill> frags)
	{
		double score = 0.0;
		double err = 1e-4;
		
		double max_int = Double.MIN_NORMAL;
		for (Hill h : frags)
		{
			if (h.getTotalIntensity() > max_int)
				max_int = h.getTotalIntensity();
		}
		
		// FIXME
		GlycanComposition gly = pep.getGlycan();
		Monosaccharide[] msList = gly.getUniqueMonosaccharides();
		
		// sort fragment list by mass, ascending
		Collections.sort(frags);
		
		double oxonium_intensity = 0.0;
		int found = 0;
		
		for (Monosaccharide m : msList)
		{
			double mono_mass = m.getMonoMass();		
			double mass_acc = mono_mass * err;
			
			// check if the frag list contains this oxonium mass, within error tolerance
			for (Hill h : frags)
			{
				
				if (Math.abs(mono_mass + 1.0 - h.getMZ()) < mass_acc) // +1 is for being singly charged
				{
					// found a monosaccharide, save the intensity
					oxonium_intensity += h.getTotalIntensity() / max_int;
					found++;
					break;
				} 
				else if (h.getMZ() > mono_mass)
				{
					// fragments are sorted, so this is out of range
					break;
				}
			}
		}
		
		
		score = found > 0 ? oxonium_intensity / found : 0;
		
		if (found > 0)
			System.out.println(score);
		
		// if the fragment list contains oxonium ions NOT explained by the glycan composition
		// we do not currently derank, as it may be a result of co-isolation
		
		return score;
	}
	
	private double glycosylation_coverage(int glycosylated_n_term, int glycosylated_c_term, int glycosylated_n_term_total, int glycosylated_c_term_total)
	{
		if (glycosylated_n_term_total + glycosylated_c_term_total > 0)
			return (0.0 + glycosylated_n_term + glycosylated_c_term) / (glycosylated_n_term_total + glycosylated_c_term_total);
		
		return 0.0;	
	}
	
	private double mean_coverage_score(int[] n_term_fragments, int[] c_term_fragments)
	{
		double score = 0.0; 
		int len = n_term_fragments.length;

		for (int i = 0; i < len; i++)
		{
			score += Math.log(n_term_fragments[i] + c_term_fragments[len - i - 1] + 1) / Math.log(3); // mean_coverage
		}
		
		score /= len;
		
		return score;
	}
	
	
	private double binomial_score(List<Hill> frags, double mass, HashMap<PeptideFragment, Hill> solution_map, int total_frags, int matched_frags)
	{
		double score = 0.0;

		// get probability of this number of fragment matches
		double fragment_match = binomial_fragments_matched(total_frags, matched_frags, 0.02, mass);
		if (fragment_match < 1e-170)
            fragment_match = 1e-170;
		
		
		// calculate fragment match intensities
		double intensity_match = intensity_score(frags, solution_map);
		if (intensity_match < 1e-170)
            intensity_match = 1e-170;
		
		// combine scores
		score = -Math.log10(fragment_match) - Math.log10(intensity_match);
		
		if(Double.isInfinite(score))
			System.out.println("Infinite score"); // FIXME include more info
		
		return score;
	}

	
	private double binomial_fragments_matched(int total_ions, int match_ions, double ion_tolerance, double mass)
	{
		double p = Math.exp((Math.log(ion_tolerance) + Math.log(2)) + Math.log(match_ions) - Math.log(mass));

		return binomial.binomialTest(total_ions, match_ions, p, AlternativeHypothesis.GREATER_THAN);
	}
	
	private double intensity_score(List<Hill> frags, HashMap<PeptideFragment, Hill> solution_map)
	{
		double score = 0.0;
		
		// get intensities from isotopic peaks
		double[] ints = new double[frags.size()];
		
		for (int i = 0; i < frags.size(); i++)
		{
			ints[i] = frags.get(i).getTotalIntensity();
		}
		
		double[] medians = medians(ints);
		
		double[] matched_ints = new double[solution_map.size()];
		
		int idx = 0;
		for (PeptideFragment iso : solution_map.keySet())
		{
			matched_ints[idx++] = solution_map.get(iso).getTotalIntensity();
		}		
		Arrays.sort(matched_ints);
		
		int last_count = matched_ints.length;

		// count number of matched intensities greater than each median
		for (int i = 0; i < medians.length; i++)
		{
			int next_count = 0;
			for (int j = matched_ints.length - 1; j >= 0; j--)
			{
				if (matched_ints[j] < medians[i])
					break;
				next_count++;
			}
			
			double s = 0.0;
			if (last_count == 0)
				s = 1;
			else if (last_count == next_count)
				s = binomial.binomialTest(last_count, next_count - 1, 0.5, AlternativeHypothesis.GREATER_THAN);
			else 
				s = binomial.binomialTest(last_count, next_count, 0.5, AlternativeHypothesis.GREATER_THAN);
			
			if (s == 0)
				s = 1e-20;
			
			score += Math.log(s);
			
			last_count = next_count;
		}		
		
		return Math.exp(score);
	}
	
	private double[] medians(double[] a)
	{
		double[] m = new double[4];
		int len = a.length;
		
		if (len == 1)
			return m;
		
		Arrays.sort(a);
		
		int index = 0;
		
		for(int i = 0; i < m.length; i++)
		{
			boolean odd = (len + index) % 2 > 0;
			
			index = (len + index) / 2;
			
			if (odd)
			{
				m[i] = (a[index-1] + a[index]) / 2;
			}
			else
				m[i] = a[index-1];
		}
		
		return m;
	}
	
}
