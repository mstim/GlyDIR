package glyDIR;

import java.text.ParseException;
import java.util.ArrayList;

import org.apache.commons.math3.util.Pair;

public class Peptide {
	private double mass = 0.0;
	private String sequence = "";
	private int fragment_index = -1;
	private String protein;
	
	private GlycanComposition glycan;
	
	private String n_term = null;
	private String c_term = null;
	
	private Composition total_composition = null;
	private Composition peptide_composition = null;
	
	private ArrayList<Pair<AminoAcid, ArrayList<Modification>>> chunks = new ArrayList<Pair<AminoAcid, ArrayList<Modification>>>();
	
	private ArrayList<Modification> mods;
	
	Pair<AminoAcid, Modification[]> seq;
	
	private boolean decoy_pep = false;
	private boolean decoy_gly = false;
	
	public Peptide(String seq, String protein)
	{
		this.protein = protein;
		sequence = seq;
		try 
		{
			sequence_parser(seq);
		}
		catch (ParseException e)
		{
			e.printStackTrace();
		}
		
	}
	
	public Peptide(Peptide pep, boolean decoy)
	{
		mass = pep.mass;
		sequence = pep.sequence; 
		glycan = pep.glycan;
		chunks = pep.reverseChunks();
		mods = pep.mods;
		seq = pep.seq;
		total_composition = pep.total_composition;
		peptide_composition = pep.peptide_composition;
		n_term = pep.n_term;
		c_term = pep.c_term;
		fragment_index = pep.fragment_index;
		protein = pep.getProtein();
		
		this.decoy_pep = decoy;
		
		if (decoy)
			sequence = reverseSequence();
	}
	
	public Peptide(Peptide pep, boolean decoy_pep, boolean decoy_gly)
	{
		this(pep, decoy_pep);
		
		this.decoy_gly = decoy_gly;
	}
	
	public Peptide(String seq, int frag_idx)
	{
		fragment_index = frag_idx;
		sequence = seq;
		try 
		{
			sequence_parser(sequence);
		}
		catch (ParseException e)
		{
			e.printStackTrace();
		}	
	}
	
	private String reverseSequence()
	{
		String seq = "";
		String glycanComp = "";
		
		for (int i = sequence.length() - 1; i >= 0; i--)
		{
			char next = sequence.charAt(i);
			if (next == '}')
			{
				int endBracket = i;
				i--;
				next = sequence.charAt(i);
				while(next != '{')
				{
			          i--;
			          next = sequence.charAt(i);
		        }

				glycanComp = sequence.substring(i, endBracket + 1);
				i--;
				
				seq += sequence.charAt(i);
			}
			else if (next == ')')
			{
				int endBracket = i;
				i--;
				next = sequence.charAt(i);
				while(next != '(')
				{
			          i--;
			          next = sequence.charAt(i);
		        }

				String modString = sequence.substring(i, endBracket + 1);
				i--;
				
				seq += sequence.charAt(i);
				seq += modString;
			}
			else
				seq += next;
		}
		
		seq += glycanComp;
		
		return seq;
	}
	
	private void sequence_parser(String seq) throws ParseException
	{
		String state = "start";
		int paren_level = 0;
		String current_mod = "";
		ArrayList<Modification> mods = new ArrayList<Modification>(); 
		ArrayList<Modification> current_mods = new ArrayList<Modification>(); 
		String current_aa = "";
		String glycan = "";
		
		int i = 0;
		char next;
		
		while (i < seq.length())
		{
			next = seq.charAt(i);
			if (next == '(')
			{
				if (state.equals("aa"))
				{
					state = "mod";
					paren_level++;
				}
			
				else if (state.equals("start") && fragment_index < 1)
				{
					state = "n_term";
					paren_level++;
				}
				
				else
				{
					paren_level++;
					
					if (!state.equals("n_term") && !state.equals("c_term") && paren_level == 1)
						current_mod += next;
				}
			}
			
			else if (next == ')')
			{
				if (state.equals("aa"))
					throw new ParseException("Invalid Sequence. ) found outside of modification, Position " + i + ". " + seq, i);
				
				else
				{
					paren_level--;
					if (paren_level == 0)
					{
						if (!current_mod.equals("")) {
							mods.add(new Modification(current_mod));
							current_mods.add(new Modification(current_mod));
						}
						
						if (state.equals("mod"))
						{
							state = "aa";
							
							if (current_aa.equals(""))
							{
								chunks.get(getChunks().size()-1).getSecond().addAll(current_mods);
							}
							else
							{
								chunks.add(Pair.create(new AminoAcid(current_aa, null), current_mods));
							}
						}
						else if (state.equals("n_term"))
						{
							if (seq.charAt(i+1) != '-')
							{
								throw new ParseException("Malformed N-terminus for " + seq, i);
							}
							
							n_term = current_mod;
							state = "aa";
							
							i++; // skip the '-' term
						}
						else if (state.equals("c_term"))
						{
							c_term = current_mod;							
						}
						
						current_mods = new ArrayList<Modification>();
						current_mod = "";
						current_aa = "";
					}
					else
					{
						current_mod += next;
					}
				}
			}
			else if (next == '|')
			{
				if (state.equals("aa"))
				{
					throw new ParseException("Invalid Sequence. | found outside of modification, Position " + i + ". " + seq, i);
				}
				else
				{
					current_mods.add(new Modification(current_mod));
					mods.add(new Modification(current_mod));
					current_mod = "";
				}
			}
			else if (next == '{')
			{
				if (state.equals("aa") || (state.equals("c_term") && paren_level == 0))
				{
					glycan = seq.substring(i);
					break;
				}
				else if(state.equals("mod") || state.equals("n_term") || state.equals("c_term") && paren_level == 0)
				{
					current_mod += next;
				}
			}
			else if (next == '-')
			{
				if (state.equals("aa"))
				{
					state = "c_term";
					if(! current_aa.equals(""))
					{
						current_mods.add(new Modification(current_mod));
						chunks.add(Pair.create(new AminoAcid(current_aa, null), current_mods));
						current_mod = "";
						current_mods = new ArrayList<Modification>();
						current_aa = "";		
					}	
				}
				else
					current_mod += next;
			}
			else if (state.equals("start"))
			{
				state = "aa";
				current_aa = next + "";				
			}
			else if (state.equals("aa"))
			{
				if (!current_aa.equals(""))
				{
					if (!current_mod.equals(""))
						current_mods.add(new Modification(current_mod));
					chunks.add(Pair.create(new AminoAcid(current_aa, null), current_mods));
					current_mod = "";
					current_mods = new ArrayList<Modification>();
					current_aa = "";	
				}
				current_aa = next + "";
			}
			else if (state.equals("mod") || state.equals("n_term") || state.equals("c_term"))
			{
				current_mod += next;			
			}
			else
				throw new ParseException("Unknown token state", i);
			
			i++;
		}
		
		if (!current_aa.equals(""))
		{
			//current_mods.add("");
			chunks.add(Pair.create(new AminoAcid(current_aa, null), current_mods));
		}
		
		if (!current_mod.equals(""))
		{
			mods.add(new Modification(current_mod));
		}
		
		if (!glycan.equals(""))
		{
			this.glycan = new GlycanComposition(glycan);					
		}
		
		this.mods = mods;		
	}

	

	public ArrayList<Pair<AminoAcid, ArrayList<Modification>>> getChunks() {
		return chunks;
	}



	public String getSequence() {
		return sequence;
	}

	public GlycanComposition getGlycan()
	{
		return glycan;
	}


	public int length() {
		return chunks.size(); 
	}
	
	public Composition getComposition()
	{
		return peptide_composition;
	}
	
	public Composition getTotalComposition()
	{
		return total_composition;
	}
	
	public boolean isDecoyPeptide()
	{
		return decoy_pep;
	}
	
	public boolean isDecoyGlycan()
	{
		return decoy_gly;
	}
	
	public ArrayList<Pair<AminoAcid, ArrayList<Modification>>> reverseChunks()
	{		
		ArrayList<Pair<AminoAcid, ArrayList<Modification>>> reverseChunks = new ArrayList<Pair<AminoAcid, ArrayList<Modification>>>();
		
		for (int i = chunks.size() - 1; i >= 0; i--)
			reverseChunks.add(chunks.get(i));
		
		return reverseChunks;
	}
	
	public String getProtein()
	{
		return protein;
	}
}
