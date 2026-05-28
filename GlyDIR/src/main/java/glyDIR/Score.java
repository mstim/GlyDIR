package glyDIR;

public class Score implements Comparable<Score> 
{
	Peptide pep;
	private double bin_score;
	private double glycan_score;
	private int stub_count;
	private int n_term_fragments;
	private int c_term_fragments;
	private double peptide_cov;
	private double total_score;
	private boolean decoy_pep;
	private boolean decoy_gly;
	
	private double pep_fdr;
	private double gly_fdr;
	private double gp_fdr;
	
	
	public Score(Peptide pep, double peptide_cov, double glycan_score, double bin_score, double total_score, boolean decoy_pep, boolean decoy_gly)
	{
		this.pep = pep;
		this.peptide_cov = peptide_cov;
		this.glycan_score = glycan_score;
		this.bin_score = bin_score;				
		this.total_score = total_score;
		this.decoy_gly = decoy_gly;
		this.decoy_pep = decoy_pep;
	}
	
	@Override
	public int compareTo(Score other) 
	{
		return Double.compare(other.total_score, total_score);
	}
	
	public String asCSV()
	{
		return "" + total_score + "," + peptide_cov + "," + glycan_score + "," + bin_score + "," + decoy_pep + "," + decoy_gly + "," + 
					pep_fdr + "," + gly_fdr + "," + gp_fdr + "," + maxFDR() + "\n";
	}
	
	public double getTotalScore()
	{
		return total_score;
	}
	
	public double getGPScore()
	{
		return bin_score;
	}
	
	public double getGlyScore()
	{
		return glycan_score;
	}
	
	public double getPepScore()
	{
		return peptide_cov;
	}
	
	public Peptide getPeptide()
	{
		return pep;
	}
	
	public boolean isDecoyGly()
	{
		return decoy_gly;
	}
	
	public boolean isDecoyPep()
	{
		return decoy_pep;
	}
	
	public void setPepFDR(double fdr)
	{
		pep_fdr = fdr;
	}
	
	public void setGlyFDR(double fdr)
	{
		gly_fdr = fdr;
	}
	
	public void setGPFDR(double fdr)
	{
		gp_fdr = fdr;
	}
	
	public double maxFDR()
	{
		return Math.max(pep_fdr, Math.max(/*gly_fdr*/ 0, /*pep_fdr + gly_fdr -*/ gp_fdr));
	}
}
