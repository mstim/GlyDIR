package glyDIR;

import java.util.HashMap;
import java.util.concurrent.atomic.AtomicInteger;

public class PeptideFragment {

	
//	Attributes
//    ----------
//    series: :class:`IonSeries`
//        The ion series this fragment is from
//    bare_mass: float
//        The unmodified mass of this fragment
//    mass: float
//        The modified, correct mass of this fragment
//    position: int
//        The peptide backbone position index this fragment came from, relative to the
//        starting terminal
//    modification_dict: :class:`~.ModificationIndex`
//        A count of the modifications on this fragment
//    flanking_amino_acids: list
//        The adjacent amino acids of the amide bond that broke to form this fragment
//    glycosylation: dict
//        A position to glycan mapping for glycan structures
//    chemical_shift: :class:`ChemicalShift`
//        An associated chemical shift
//    composition: :class:`~.Composition`
//        The elemental composition of this fragment
	
	private IonSeries series; 
	private double bare_mass;
	private double mass;
	private HashMap<String, AtomicInteger> modification_count;
	private AminoAcid[] flanking_amino_acids;
	
	private boolean glycosylation; 
	// private glycosylation mapping
	private Composition chemical_shift;
	private Composition composition;
	
	private AminoAcid residue;
	private int position;
	
	public PeptideFragment(IonSeries series, AminoAcid aa, HashMap<String, AtomicInteger> modification_count, double mass, 
			boolean glycosylation, Composition chemical_shift, AminoAcid[] flanking_amino_acids, Composition composition, int position)
	{
		this.residue = aa;
		this.series = series;
		this.bare_mass = mass;
		this.mass = mass;
		this.modification_count = modification_count;
		this.flanking_amino_acids = flanking_amino_acids;
		this.glycosylation = glycosylation;
		this.chemical_shift = chemical_shift;
		this.composition = composition;
		this.position = position;
		
		// update mass with modifications
	}

	public IonSeries getSeries()
	{
		return series;
	}
	
	public double getMass()
	{
		return mass;
	}
	
	public int getPosition()
	{
		return position;
	}
	
	public boolean isGlycosylated()
	{
		return glycosylation;
	}
	
	public HashMap<String, AtomicInteger> getModifications()
	{
		return modification_count;
	}
}
