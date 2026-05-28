package glyDIR;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Scanner;
import java.io.BufferedReader;
import java.io.File;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.net.URISyntaxException;
import java.nio.charset.StandardCharsets;

public class CompositionConstants {
	
	final static String DATA_FILE = "/compositions.csv";
	
	public static double[][] AC_FREQ; 
	public static double[][] AG_FREQ; 
	public static double[][] AL_FREQ; 
	public static double[][] AM_FREQ; 
	public static double[][] AR_FREQ; 
	public static double[][] AS_FREQ; 
	public static double[][] AT_FREQ; 
	public static double[][] AU_FREQ; 
	public static double[][] B_FREQ; 
	public static double[][] BA_FREQ; 
	public static double[][] BE_FREQ; 
	public static double[][] BH_FREQ; 
	public static double[][] BI_FREQ; 
	public static double[][] BK_FREQ; 
	public static double[][] BR_FREQ; 
	public static double[][] C_FREQ; 
	public static double[][] CA_FREQ; 
	public static double[][] CD_FREQ; 
	public static double[][] CE_FREQ; 
	public static double[][] CF_FREQ; 
	public static double[][] CL_FREQ; 
	public static double[][] CM_FREQ; 
	public static double[][] CN_FREQ; 
	public static double[][] CO_FREQ; 
	public static double[][] CR_FREQ; 
	public static double[][] CS_FREQ; 
	public static double[][] CU_FREQ; 
	public static double[][] DB_FREQ; 
	public static double[][] DS_FREQ; 
	public static double[][] DY_FREQ; 
	public static double[][] ER_FREQ; 
	public static double[][] ES_FREQ; 
	public static double[][] EU_FREQ; 
	public static double[][] F_FREQ; 
	public static double[][] FE_FREQ; 
	public static double[][] FM_FREQ; 
	public static double[][] FR_FREQ; 
	public static double[][] GA_FREQ; 
	public static double[][] GD_FREQ; 
	public static double[][] GE_FREQ; 
	public static double[][] H_FREQ;
	public static double[][] HP_FREQ; 
	public static double[][] HE_FREQ; 
	public static double[][] HF_FREQ; 
	public static double[][] HG_FREQ; 
	public static double[][] HO_FREQ; 
	public static double[][] HS_FREQ; 
	public static double[][] I_FREQ; 
	public static double[][] IN_FREQ; 
	public static double[][] IR_FREQ; 
	public static double[][] K_FREQ; 
	public static double[][] KR_FREQ; 
	public static double[][] LA_FREQ; 
	public static double[][] LI_FREQ; 
	public static double[][] LR_FREQ; 
	public static double[][] LU_FREQ; 
	public static double[][] MD_FREQ; 
	public static double[][] MG_FREQ; 
	public static double[][] MN_FREQ; 
	public static double[][] MO_FREQ; 
	public static double[][] MT_FREQ;
	public static double[][] N_FREQ; 
	public static double[][] NA_FREQ; 
	public static double[][] NB_FREQ;
	public static double[][] ND_FREQ; 
	public static double[][] NE_FREQ; 
	public static double[][] NI_FREQ; 
	public static double[][] NO_FREQ; 
	public static double[][] NP_FREQ; 
	public static double[][] O_FREQ; 
	public static double[][] OS_FREQ; 
	public static double[][] P_FREQ; 
	public static double[][] PA_FREQ; 
	public static double[][] PB_FREQ; 
	public static double[][] PD_FREQ; 
	public static double[][] PM_FREQ; 
	public static double[][] PO_FREQ; 
	public static double[][] PR_FREQ; 
	public static double[][] PT_FREQ; 
	public static double[][] PU_FREQ; 
	public static double[][] RA_FREQ; 
	public static double[][] RB_FREQ; 
	public static double[][] RE_FREQ; 
	public static double[][] RF_FREQ; 
	public static double[][] RG_FREQ; 
	public static double[][] RH_FREQ; 
	public static double[][] RN_FREQ; 
	public static double[][] RU_FREQ; 
	public static double[][] S_FREQ;
	public static double[][] SB_FREQ; 
	public static double[][] SC_FREQ; 
	public static double[][] SE_FREQ; 
	public static double[][] SG_FREQ; 
	public static double[][] SI_FREQ;
	public static double[][] SM_FREQ; 
	public static double[][] SN_FREQ; 
	public static double[][] SR_FREQ; 
	public static double[][] TA_FREQ; 
	public static double[][] TB_FREQ; 
	public static double[][] TC_FREQ; 
	public static double[][] TE_FREQ; 
	public static double[][] TH_FREQ; 
	public static double[][] TI_FREQ; 
	public static double[][] TL_FREQ; 
	public static double[][] TM_FREQ; 
	public static double[][] U_FREQ; 
	public static double[][] UUH_FREQ; 
	public static double[][] UUO_FREQ; 
	public static double[][] UUP_FREQ; 
	public static double[][] UUQ_FREQ; 
	public static double[][] UUS_FREQ;
	public static double[][] UUT_FREQ; 
	public static double[][] V_FREQ; 
	public static double[][] W_FREQ; 
	public static double[][] XE_FREQ; 
	public static double[][] Y_FREQ; 
	public static double[][] YB_FREQ; 
	public static double[][] ZN_FREQ; 
	public static double[][] ZR_FREQ; 
	public static double[][] EA_FREQ; 
	
	static
	{
		HashMap<String, double[][]> frequencies = new HashMap<String, double[][]>();
		ArrayList<double[]> data = new ArrayList<double[]>();		

		BufferedReader reader = new BufferedReader(new InputStreamReader(CompositionConstants.class.getResourceAsStream(DATA_FILE), StandardCharsets.UTF_8));
		
		String name = "";
		
		String s;
		try {
			while((s = reader.readLine()) != null)
			{
				String[] line = s.split(",");
				String current_name = line[0];
				
				if (!current_name.equals(name) && !data.isEmpty())
				{
					// save previous lines
					double[][] temp = data.stream().toArray(double[][]::new);
					frequencies.put(name, temp);
					
					data.clear();
				}
				
				name = current_name;
				double[] d = {Double.parseDouble(line[1]), Double.parseDouble(line[2]), Double.parseDouble(line[3])}; 
				// save current line
				data.add(d);
			}
		} catch (NumberFormatException e) {
			// TODO Auto-generated catch block
			e.printStackTrace();
		} catch (IOException e) {
			// TODO Auto-generated catch block
			e.printStackTrace();
		}
	

	
		AC_FREQ = frequencies.get("Ac");
		AG_FREQ = frequencies.get("Ag");
		AL_FREQ = frequencies.get("Al");
		AM_FREQ = frequencies.get("Am");
		AR_FREQ = frequencies.get("Ar");
		AS_FREQ = frequencies.get("As");
		AT_FREQ = frequencies.get("At");
		AU_FREQ = frequencies.get("Au");
		B_FREQ = frequencies.get("B");
		BA_FREQ = frequencies.get("Ba");
		BE_FREQ = frequencies.get("Be");
		BH_FREQ = frequencies.get("Bh");
		BI_FREQ = frequencies.get("Bi");
		BK_FREQ = frequencies.get("Bk");
		BR_FREQ = frequencies.get("Br");
		C_FREQ = frequencies.get("C");
		CA_FREQ = frequencies.get("Ca");
		CD_FREQ = frequencies.get("Cd");
		CE_FREQ = frequencies.get("Ce");
		CF_FREQ = frequencies.get("Cf");
		CL_FREQ = frequencies.get("Ct");
		CM_FREQ = frequencies.get("Cm");
		CN_FREQ = frequencies.get("Cn");
		CO_FREQ = frequencies.get("Co");
		CR_FREQ = frequencies.get("Cr");
		CS_FREQ = frequencies.get("Cs");
		CU_FREQ = frequencies.get("Cu");
		DB_FREQ = frequencies.get("Db");
		DS_FREQ = frequencies.get("Ds");
		DY_FREQ = frequencies.get("Dy");
		ER_FREQ = frequencies.get("Er");
		ES_FREQ = frequencies.get("Es");
		EU_FREQ = frequencies.get("Eu");
		F_FREQ = frequencies.get("F");
		FE_FREQ = frequencies.get("Fe");
		FM_FREQ = frequencies.get("Fm");
		FR_FREQ = frequencies.get("Fr");
		GA_FREQ = frequencies.get("Ga");
		GD_FREQ = frequencies.get("Gd");
		GE_FREQ = frequencies.get("Ge");
		H_FREQ = frequencies.get("H");
		HP_FREQ = frequencies.get("H+");
		HE_FREQ = frequencies.get("He");
		HF_FREQ = frequencies.get("Hf");
		HG_FREQ = frequencies.get("Hg");
		HO_FREQ = frequencies.get("Ho");
		HS_FREQ = frequencies.get("Hs");
		I_FREQ = frequencies.get("I");
		IN_FREQ = frequencies.get("In");
		IR_FREQ = frequencies.get("Ir");
		K_FREQ = frequencies.get("K");
		KR_FREQ = frequencies.get("Kr");
		LA_FREQ = frequencies.get("La");
		LI_FREQ = frequencies.get("Li");
		LR_FREQ = frequencies.get("Lr");
		LU_FREQ = frequencies.get("Lu");
		MD_FREQ = frequencies.get("Md");
		MG_FREQ = frequencies.get("Mg");
		MN_FREQ = frequencies.get("Mn");
		MO_FREQ = frequencies.get("Mo");
		MT_FREQ = frequencies.get("Mt");
		N_FREQ = frequencies.get("N");
		NA_FREQ = frequencies.get("Na");
		NB_FREQ = frequencies.get("Nb");
		ND_FREQ = frequencies.get("Nd");
		NE_FREQ = frequencies.get("Ne");
		NI_FREQ = frequencies.get("Ni");
		NO_FREQ = frequencies.get("No");
		NP_FREQ = frequencies.get("Np");
		O_FREQ = frequencies.get("O");
		OS_FREQ = frequencies.get("Os");
		P_FREQ = frequencies.get("P");
		PA_FREQ = frequencies.get("Pa");
		PB_FREQ = frequencies.get("Pb");
		PD_FREQ = frequencies.get("Pd");
		PM_FREQ = frequencies.get("Pm");
		PO_FREQ = frequencies.get("Po");
		PR_FREQ = frequencies.get("Pr");
		PT_FREQ = frequencies.get("Pt");
		PU_FREQ = frequencies.get("Pu");
		RA_FREQ = frequencies.get("Ra");
		RB_FREQ = frequencies.get("Rb");
		RE_FREQ = frequencies.get("Re");
		RF_FREQ = frequencies.get("Rf");
		RG_FREQ = frequencies.get("Rg");
		RH_FREQ = frequencies.get("Rh");
		RN_FREQ = frequencies.get("Rn");
		RU_FREQ = frequencies.get("Ru");
		S_FREQ = frequencies.get("S");
		SB_FREQ = frequencies.get("Sb");
		SC_FREQ = frequencies.get("Sc");
		SE_FREQ = frequencies.get("Se");
		SG_FREQ = frequencies.get("Sg");
		SI_FREQ = frequencies.get("Si");
		SM_FREQ = frequencies.get("Sm");
		SN_FREQ = frequencies.get("Sn");
		SR_FREQ = frequencies.get("Sr");
		TA_FREQ = frequencies.get("Ta");
		TB_FREQ = frequencies.get("Tb");
		TC_FREQ = frequencies.get("Tc");
		TE_FREQ = frequencies.get("Te");
		TH_FREQ = frequencies.get("Th");
		TI_FREQ = frequencies.get("Ti");
		TL_FREQ = frequencies.get("Tl");
		TM_FREQ = frequencies.get("Tm");
		U_FREQ = frequencies.get("U");
		UUH_FREQ = frequencies.get("Uuh");
		UUO_FREQ = frequencies.get("Uuo");
		UUP_FREQ = frequencies.get("Uup");
		UUQ_FREQ = frequencies.get("Uuq");
		UUS_FREQ = frequencies.get("Uus");
		UUT_FREQ = frequencies.get("Uut");
		V_FREQ = frequencies.get("V");
		W_FREQ = frequencies.get("W");
		XE_FREQ = frequencies.get("Xe");
		Y_FREQ = frequencies.get("Y");
		YB_FREQ = frequencies.get("Yb");
		ZN_FREQ = frequencies.get("Zn");
		ZR_FREQ = frequencies.get("Zr");
		EA_FREQ = frequencies.get("e*");
		
	}
}
