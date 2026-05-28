package glyDIR;

import java.util.List;

public class PairedSpectra 
{
	private IsotopicPattern precursor;
	private List<Hill> products;
	private int z;
	private double neutral_mass;
	
	public PairedSpectra(IsotopicPattern precursor, List<Hill> products)
	{
		this.precursor = precursor;
		this.products = products;
		this.z = precursor.z;
		this.neutral_mass = precursor.apexMz * z - z;
	}
	
	public double getNeutralMass()
	{
		return neutral_mass;
	}
	
	public int getCharge()
	{
		return z;
	}
	
	public IsotopicPattern getPrecursor()
	{
		return precursor;
	}
	
	public List<Hill> getProducts()
	{
		return products;
	}
	
	public int getScan()
	{
		return precursor.getApexScan();
	}
	
	
}
