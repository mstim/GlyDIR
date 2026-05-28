package glyDIR;


public class Monosaccharide implements Comparable<Monosaccharide>
{
	private int count;
	private String name;
	private double mass;
	private double mono_mass; // monoisotopic mass
	private Composition comp;
	
	
	public Monosaccharide(String name, double mass, double mono_mass, Composition comp)
	{
		this.name = name;
		this.mass = mass;
		this.mono_mass = mono_mass;
		this.comp = comp;
		count = 1;
	}
	
	public Monosaccharide(String name, double mass, double mono_mass, Composition comp, int count)
	{
		this.name = name;
		this.mass = mass;
		this.mono_mass = mono_mass;
		this.comp = comp;
		this.count = count;
	}
	
	public void increment()
	{
		count++;
	}
	
	public void incrementBy(int i)
	{
		count += i;
	}
	
	public void decrement()
	{
		count--;
	}
	
	public void decrementBy(int i)
	{
		count -= i;
	}
	
	public String getName()
	{
		return name;
	}
	
	public double getMass()
	{
		return mass;
	}
	
	public Composition getComposition()
	{
		return comp;
	}
	
	public int getCount()
	{
		return count;
	}
	
	public double getMonoMass()
	{
		return mono_mass;
	}

	@Override
	public int compareTo(Monosaccharide other) {
		return name.compareTo(other.name);
	}
	
	
}
