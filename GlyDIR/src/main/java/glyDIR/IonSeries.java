package glyDIR;


public class IonSeries {

	String name;
	public int direction;
	boolean includes_peptide;
	public double mass_shift;
	Composition composition_shift;
	int int_code;
	
	SeriesType type;

	public IonSeries(String name, int direction, boolean includes_peptide, double mass_shift, Composition composition_shift, int int_code)
	{
		type = fromName(name);
		this.name = type.getName();
		
		if (direction == 0)
		{
			this.direction = type.direction;			
		}
		
		if (composition_shift == null)
		{
			composition_shift = new Composition(type.composition);
		}
		
		if (mass_shift == 0.0)
		{
			mass_shift = composition_shift.get_mass();
		}
		
		this.mass_shift = mass_shift;
		this.includes_peptide = includes_peptide;
		this.composition_shift = composition_shift;
		this.int_code = int_code;
	}
	
	private SeriesType fromName(String name)
	{
		switch(name)
		{
			case "a":
				return SeriesType.A;
			case "b":
				return SeriesType.B;
			case "c":
				return SeriesType.C;
			case "x":
				return SeriesType.X;
			case "y": 
				return SeriesType.Y;
			case "z":
				return SeriesType.Z;
			case "zp":
				return SeriesType.ZP;
			case "oxonium":
				return SeriesType.OXONIUM_ION;
			case "stub":
				return SeriesType.STUB;
			default:
				return null;				
		}
	}
	
	public IonSeries(String name)
	{
		this(name, 0, true, 0.0, null, -1);
	}
	
	public enum SeriesType 
	{
		A("a", 1, "-CHO"), B("b", 1, "-H"), C("c", 1, "NH2"),
		X("x", -1, "-H+CO2"), Y("y", -1, "H"), Z("z", -1, "NH"),
		ZP("zp", -1, "NH2"),
		OXONIUM_ION("oxonium", 0, ""),
		STUB("stub", 0, "");
		
		String name;
		int direction;
		String composition;
		
		private SeriesType(String name, int dir, String comp)
		{
			this.name = name;
			this.direction = dir;
			this.composition = comp;
		}
		
		public String getName()
		{
			return name;
		}
		
		public String getComposition()
		{
			return composition;
		}
		
		public int getDirection()
		{
			return direction;
		}
	}
}
