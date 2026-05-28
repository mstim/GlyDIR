package glyDIR;

import java.util.HashMap;

public class MatchObject {
	public HashMap<PeptideFragment, Hill> solution_map;
	public int total_frags;
	public int matched_frags;
	public int[] n_term_fragments;
	public int[] c_term_fragments;
	public int glycosylated_n_term;
	public int glycosylated_c_term;
	public int glycosylated_n_term_total;
	public int glycosylated_c_term_total;
	public int stub_count;
	public int[] core_fragments;
	
	public MatchObject(HashMap<PeptideFragment, Hill> solution_map, int total_frags, int matched_frags,
			int[] n_term_fragments, int[] c_term_fragments, int glycosylated_n_term, int glycosylated_c_term,
			int glycosylated_n_term_total, int glycosylated_c_term_total, int[] core_fragments, int stub_count) 
	{
		this.solution_map = solution_map;
		this.total_frags = total_frags;
		this.matched_frags = matched_frags;
		this.n_term_fragments = n_term_fragments;
		this.c_term_fragments = c_term_fragments;
		this.glycosylated_n_term = glycosylated_n_term;
		this.glycosylated_c_term = glycosylated_c_term;
		this.glycosylated_n_term_total = glycosylated_n_term_total;
		this.glycosylated_c_term_total = glycosylated_c_term_total;
		this.stub_count = stub_count;
		this.core_fragments = core_fragments;
	}

	
}
