package glyDIR;

import java.util.HashMap;
import java.util.concurrent.atomic.AtomicInteger;

public class Composition {

	private double running_mass; 
	private HashMap<String, AtomicInteger> element_count;
	private String chemical_formula;
	
	public Composition(String residue) 
	{
		running_mass = 0.0;
		element_count = new HashMap<String, AtomicInteger>();
		chemical_formula = residue;
		
		if (!residue.equals(""))
			from_formula(residue);
	}
	
	public String generate_formula()
	{
		String formula = "";
		
		for (String key : element_count.keySet())
		{
			formula = formula + key + element_count.get(key);
		}
		
		chemical_formula = formula; 
		return chemical_formula;
	}

	public double get_mass() 
	{
		return running_mass;
	}

	public void minus(Composition composition) 
	{
		HashMap<String, AtomicInteger> eles = composition.get_elements();
		for (String key : eles.keySet())
		{
			from_formula("-" + key + eles.get(key));
		}
		
		generate_formula();
	}
	
	public HashMap<String, AtomicInteger> get_elements() 
	{
		return element_count;
	}
	
	public void plus(Composition composition)
	{
		HashMap<String, AtomicInteger> eles = composition.get_elements();
		for (String key : eles.keySet())
		{
			from_formula(key + eles.get(key));
		}
		
		generate_formula();
	}
	
	private void from_formula(String formula) 
	{
		String[] tokens = formula.split("(?=-|\\+)"); 
		
		for (String t : tokens)
			from_chemical_formula(t);  
	}
	
	private void from_chemical_formula(String token)
	{
		// check sign
		int sign = token.charAt(0) == '-' ? -1 : 1;
		
		if (sign < 0)
			token = token.substring(1);
		
		// split the string just before each capital letter, as that's the start of an element
		// eg H2O -> H2, O ; NO3 -> N, O3 ; C[12]02 -> C[12], O2
		String[] eles = token.split("(?=[A-Z])"); 
		
		for (String e : eles)
		{
			// get the element code 
			Element ele = to_element(e.split("[\\d]+")[0]); 
			String key = ele.getName(); 
			
			int iso = 0;
			int count = 1;			
			
			if (e.contains("[")) // get the isotope (in brackets)
			{
				String[] temp = e.split("\\W");
				iso = Integer.getInteger(temp[1]);
				key = key + "[" + iso + "]";
				
				if (temp.length > 2)
					count = Integer.getInteger(temp[2]);
				
			} 
			else if (e.matches(".+[0-9]")) // get the count 
			{
				String[] temp = e.split("[a-zA-Z]+");
				count = Integer.parseInt(temp[1]);
			}
			
			double isotopic_mass = getIsotopicMass(ele, iso);									
			
			if (!element_count.containsKey(key))
				element_count.put(key, new AtomicInteger(0));
			
			element_count.get(key).addAndGet(sign * count);
			
			running_mass += count*sign*isotopic_mass;
		}				
	}
	
	public static Composition from_amino_acids(String sequence)
	{
		Composition comp = new Composition(new AminoAcid(sequence.charAt(0) + "", "").getComposition().chemical_formula);
		
		// convert the sequence to chemical compositions
		for (int i = 1; i < sequence.length(); i++)
		{
			AminoAcid aa = new AminoAcid(sequence.charAt(i) + "", "");
			comp.plus(aa.getComposition());
		}
		
		return comp;
	}
	
	private Element to_element(String s)
	{
		for (Element e : Element.values())
		{
			if (e.getName().equals(s))
				return e;
		}
		
		return null;
	}

	
	private enum Element {
		AC("Ac", CompositionConstants.AC_FREQ), AG("Ag", CompositionConstants.AG_FREQ), AL("Al", CompositionConstants.AL_FREQ), 
		AM("Am", CompositionConstants.AM_FREQ), AR("Ar", CompositionConstants.AR_FREQ), AS("As", CompositionConstants.AS_FREQ), 
		AT("At", CompositionConstants.AT_FREQ), AU("Au", CompositionConstants.AU_FREQ), B("B", CompositionConstants.B_FREQ), 
		BA("Ba", CompositionConstants.BA_FREQ), BE("Be", CompositionConstants.BE_FREQ), BH("Bh", CompositionConstants.BH_FREQ), 
		BI("Bi", CompositionConstants.BI_FREQ), BK("Bk", CompositionConstants.BK_FREQ), BR("Br", CompositionConstants.BR_FREQ), 
		C("C", CompositionConstants.C_FREQ), CA("Ca", CompositionConstants.CA_FREQ), CD("Cd", CompositionConstants.CD_FREQ), 
		CE("Ce", CompositionConstants.CE_FREQ), CF("Cf", CompositionConstants.CF_FREQ), CL("Cl", CompositionConstants.CL_FREQ), 
		CM("Cm", CompositionConstants.CM_FREQ), CN("Cn", CompositionConstants.CN_FREQ), CO("Co", CompositionConstants.CO_FREQ), 
		CR("Cr", CompositionConstants.CR_FREQ), CS("Cs", CompositionConstants.CS_FREQ), CU("Cu", CompositionConstants.CU_FREQ), 
		DB("DB", CompositionConstants.DB_FREQ), DS("Ds", CompositionConstants.DS_FREQ), DY("Dy", CompositionConstants.DY_FREQ), 
		ER("Er", CompositionConstants.ER_FREQ), ES("Es", CompositionConstants.ES_FREQ), EU("Eu", CompositionConstants.EU_FREQ),
		F("F", CompositionConstants.F_FREQ), FE("Fe", CompositionConstants.FE_FREQ), FM("Fm", CompositionConstants.FM_FREQ), 
		FR("Fr", CompositionConstants.FR_FREQ), GA("Ga", CompositionConstants.GA_FREQ), GD("Gd", CompositionConstants.GD_FREQ), 
		GE("Ge", CompositionConstants.GE_FREQ), H("H", CompositionConstants.H_FREQ), HP("H+", CompositionConstants.HP_FREQ),
		HE("He", CompositionConstants.HE_FREQ), HF("Hf", CompositionConstants.HF_FREQ), HG("Hg", CompositionConstants.HG_FREQ), 
		HO("Ho", CompositionConstants.HO_FREQ), HS("Hs", CompositionConstants.HS_FREQ), I("I", CompositionConstants.I_FREQ), 
		IN("In", CompositionConstants.IN_FREQ), IR("Ir", CompositionConstants.IR_FREQ), K("K", CompositionConstants.K_FREQ), 
		KR("Kr", CompositionConstants.KR_FREQ), LA("La", CompositionConstants.LA_FREQ), LI("Li", CompositionConstants.LI_FREQ), 
		LR("Lr", CompositionConstants.LR_FREQ), LU("Lu", CompositionConstants.LU_FREQ), MD("Md", CompositionConstants.MD_FREQ), 
		MG("Mg", CompositionConstants.MG_FREQ), MN("Mn", CompositionConstants.MN_FREQ), MO("Mo", CompositionConstants.MO_FREQ), 
		MT("Mt", CompositionConstants.MT_FREQ), N("N", CompositionConstants.N_FREQ), NA("Na", CompositionConstants.NA_FREQ), 
		NB("Nb", CompositionConstants.NB_FREQ), ND("Nd", CompositionConstants.ND_FREQ), NE("Ne", CompositionConstants.NE_FREQ),
		NI("Ni", CompositionConstants.NI_FREQ), NO("No", CompositionConstants.NO_FREQ), NP("Np", CompositionConstants.NP_FREQ), 
		O("O", CompositionConstants.O_FREQ), OS("Os", CompositionConstants.OS_FREQ), P("P", CompositionConstants.P_FREQ), 
		PA("Pa", CompositionConstants.PA_FREQ), PB("Pb", CompositionConstants.PB_FREQ), PD("Pd", CompositionConstants.PD_FREQ), 
		PM("Pm", CompositionConstants.PM_FREQ), PO("Po", CompositionConstants.PO_FREQ), PR("Pr", CompositionConstants.PR_FREQ), 
		PT("Pt", CompositionConstants.PT_FREQ), PU("Pu", CompositionConstants.PU_FREQ), RA("Ra", CompositionConstants.RA_FREQ), 
		RB("Rb", CompositionConstants.RB_FREQ), RE("Re", CompositionConstants.RE_FREQ), RF("Rf", CompositionConstants.RF_FREQ), 
		RG("Rg", CompositionConstants.RG_FREQ), RH("Rh", CompositionConstants.RH_FREQ), RN("Rn", CompositionConstants.RN_FREQ), 
		RU("Ru", CompositionConstants.RU_FREQ), S("S", CompositionConstants.S_FREQ), SB("Sb", CompositionConstants.SB_FREQ), 
		SC("Sc", CompositionConstants.SC_FREQ), SE("Se", CompositionConstants.SE_FREQ), SG("Sg", CompositionConstants.SG_FREQ), 
		SI("Si", CompositionConstants.SI_FREQ), SM("Sm", CompositionConstants.SM_FREQ), SN("Sn", CompositionConstants.SN_FREQ), 
		SR("Sr", CompositionConstants.SR_FREQ), TA("Ta", CompositionConstants.TA_FREQ), TB("Tb", CompositionConstants.TB_FREQ), 
		TC("Tc", CompositionConstants.TC_FREQ), TE("Te", CompositionConstants.TE_FREQ), TH("Th", CompositionConstants.TH_FREQ), 
		TI("Ti", CompositionConstants.TI_FREQ), TL("Tl", CompositionConstants.TL_FREQ), TM("Tm", CompositionConstants.TM_FREQ), 
		U("U", CompositionConstants.U_FREQ), UUH("Uuh", CompositionConstants.UUH_FREQ), UUO("Uuo", CompositionConstants.UUO_FREQ), 
		UUP("Uup", CompositionConstants.UUP_FREQ), UUQ("Uuq", CompositionConstants.UUQ_FREQ), UUS("Uus", CompositionConstants.UUS_FREQ), 
		UUT("Uut", CompositionConstants.UUT_FREQ), V("V", CompositionConstants.V_FREQ), W("W", CompositionConstants.W_FREQ), 
		XE("Xe", CompositionConstants.XE_FREQ), Y("Y", CompositionConstants.Y_FREQ), YB("Yb", CompositionConstants.YB_FREQ), 
		ZN("Zn", CompositionConstants.ZN_FREQ), ZR("ZR", CompositionConstants.ZR_FREQ), EA("e*", CompositionConstants.EA_FREQ);
		
		String name;
		double[][] freq;
		
		Element(String name, double[][] freq)
		{
			this.name = name;
			this.freq = freq;
		}
		
		double[][] getIsotopes()
		{
			return freq;
		}
		
		String getName()
		{
			return name;
		}
	}


	public double getIsotopicMass(Element e, int isotope)
	{
		double[][] iso = e.getIsotopes();
		
		for (int i = 0; i < iso.length; i++)
		{
			if (isotope == (int) iso[i][0])
				return iso[i][1];
		}
		
		return iso[0][1];
	}
	
}
