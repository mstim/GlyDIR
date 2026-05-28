package glyDIR;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;

public class AminoAcid {

	private double mass;
	private Composition composition;
	private ArrayList<String> neutral_loss;
	
	private Residue residue;
	
	public AminoAcid(String symbol, String name)
	{
		this.mass = 0.0;
		
		if (symbol != null && !symbol.equals(""))
			parse_symbol(symbol);
		else if (name != null && !name.equals(""))
			parse_name(name);
		
		this.neutral_loss = residue_to_neutral_loss(name);
	}
	
	private void parse_symbol(String symbol)
	{
		this.residue = symbol_to_residue(symbol);
		parse_name(residue.name);
	}
	
	private Residue symbol_to_residue(String symbol)
	{
		switch(symbol)
		{
			case "A":
				return Residue.A;
			case "R":
				return Residue.R;
			case "N":
				return Residue.N;
			case "D":
				return Residue.D;
			case "C": 
				return Residue.C;
			case "E":
				return Residue.E;
			case "Q": 
				return Residue.Q;
			case "G": 
				return Residue.G;
			case "H":
				return Residue.H;
			case "I":
				return Residue.I;
			case "L": 
				return Residue.L;
			case "K":
				return Residue.K;
			case "M":
				return Residue.M;
			case "F":
				return Residue.F;
			case "P":
				return Residue.P;
			case "S": 
				return Residue.S;
			case "T":
				return Residue.T;
			case "W":
				return Residue.W;
			case "Y": 
				return Residue.Y;
			case "V":
				return Residue.V;
			case "U": 
				return Residue.U;
			case "O":
				return Residue.O;
			case "X":
				return Residue.X;
			default:
				return null;						
		}
	}
	
	private void parse_name(String name) 
	{
		if (residue == null)
			residue = name_to_residue(name);
		this.composition = new Composition(residue.composition);
        this.mass = this.composition.get_mass();
	}
	
	private Residue name_to_residue(String name)
	{
		switch(name)
		{
			case "Ala":
				return Residue.A;
			case "Arg":
				return Residue.R;
			case "Asn":
				return Residue.N;
			case "Asp":
				return Residue.D;
			case "Cys": 
				return Residue.C;
			case "Glu":
				return Residue.E;
			case "Gln": 
				return Residue.Q;
			case "Gly": 
				return Residue.G;
			case "His":
				return Residue.H;
			case "Ile":
				return Residue.I;
			case "Leu": 
				return Residue.L;
			case "Lys":
				return Residue.K;
			case "Met":
				return Residue.M;
			case "Phe":
				return Residue.F;
			case "Pro":
				return Residue.P;
			case "Ser": 
				return Residue.S;
			case "Thr":
				return Residue.T;
			case "Trp":
				return Residue.W;
			case "Tyr": 
				return Residue.Y;
			case "Val":
				return Residue.V;
			case "Sec": 
				return Residue.U;
			case "Pyl":
				return Residue.O;
			case "Unk":
				return Residue.X;
			default:
				return null;						
		}
	}
	
	private ArrayList<String> residue_to_neutral_loss(String name)
	{
		// FIXME tracking neutral_loss is not yet implemented
		return neutral_loss;
	}
	
	public Residue getResidue()
	{
		return residue;
	}
	 
	public double getMass()
	{
		return mass;
	}
	
	public String getName()
	{
		return residue.name;
	}
	
	public String getSymbol()
	{
		return residue.symbol;
	}
	
	public Composition getComposition()
	{
		return composition;
	}
	
	public boolean equals(AminoAcid aa)
	{
		return this.getName() == aa.getName();
	}
	
	public enum Residue
	{
		A("Ala", "A", "C3H5NO"), R("Arg", "R", "C6H12N4O1"), N("Asn", "N", "C4H6N2O2"), D("Asp", "D", "C4H5N1O3"), 
		C("Cys", "C", "C3H5N1O1S1"), E("Glu", "E", "C5H7NO3"), Q("Gln", "Q", "C5H8N2O2"), 
		G("Gly", "G", "C2H3N1O1"), H("His", "H", "C6H7N3O1"), I("Ile", "I",  "C6H11N1O1"), L("Leu", "L", "C6H11N1O1"), 
		K("Lys", "K", "C6H12N2O1"), M("Met", "M", "C5H9N1O1S1"), F("Phe", "F", "C9H9N1O1"),
		P("Pro", "P", "C5H7N1O1"), S("Ser", "S", "C3H5N1O2"), T("Thr", "T", "C4H7N1O2"), W("Trp", "W", "C11H10N2O1"), 
		Y("Tyr", "Y", "C9H9N1O2"), V("Val", "V", "C5H9N1O1"), U("Sec", "U", "C3H5NO1Se"),
		O("Pyl", "O", "C12H19N3O2"), X("Unk", "X", "");
		
		String name;
		String symbol;
		String composition;
		
		Residue(String n, String sym, String comp)
		{
			this.name = n;
			this.symbol = sym;
			this.composition = comp;
		}
		
		public String toString()
		{
			return name;
		}
		
		public String getName()
		{
			return name;
		}
		
		public String getSymbol()
		{
			return symbol;
		}
		
		public String getComposition()
		{
			return composition;
		}
	}
 
}
