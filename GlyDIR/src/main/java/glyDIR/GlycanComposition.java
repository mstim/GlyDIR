package glyDIR;

import java.util.HashMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.concurrent.atomic.AtomicInteger;

import javax.json.JsonArray;
import javax.json.JsonObject;

public class GlycanComposition {
	
	private HashMap<String, Monosaccharide> monosaccharideCount = new HashMap<String, Monosaccharide>();
	private int msCount;
	private Monosaccharide[] msList;
	private int position;

	public GlycanComposition(String glycan)
	{
		if (glycan.contains("{"))
			glycan = glycan.substring(1, glycan.length() - 1); // strip {}
		parseGlycan(glycan);
		this.position = 0;
	}
	
	public void setPosition(int position)
	{
		this.position = position;
	}
	
	public void parseGlycan(String s)
	{
		String[] parts = s.split("$");
		String[] tokens = parts[0].split("; ");
		String reduced = ""; // ?
		msCount = 0;
		
		if (parts.length == 2)
		{
			reduced = parts[1];
		}
		
		for (String token: tokens)
		{
			// parse token
			String[] temp = token.split(":");
			String residue = temp[0];
			if(residue.charAt(0) == '@')
				residue = residue.substring(1);
			
			int count = Integer.parseInt(temp[1]);
			
			// check if this string's been cached
			if (monosaccharideCount.containsKey(residue))
			{
				monosaccharideCount.get(residue).incrementBy(count);
			}
			else
			{
				monosaccharideCount.put(residue, initFromName(residue, count));				
			}
			msCount += count;
		}
	}
	
	private Monosaccharide initFromName(String name, int count)
	{
		JsonObject foundMod = null; 
		boolean found = false;
		
		JsonObject terms = MonosaccharideConstants.modObject.getJsonObject("terms");
		
		for (String key : terms.keySet())
		{
			JsonObject mod = terms.getJsonObject(key);
			
			// does the name or the alt names match the given name?
			if (name.equals(mod.getString("name")))
			{
				found = true;
			}
			else
			{
				JsonArray alts = mod.getJsonArray("synonym");
				for (int j = 0; j < alts.size(); j++)
				{
					String altname = alts.getString(j);
					if (name.equals(altname))
						found = true;
				}
			}
			
			if (found)
			{
				foundMod = mod;
				break;
			}
		}
		
		if (foundMod != null)
		{
			double mono_mass = Double.parseDouble(foundMod.get("has_monoisotopic_mass").toString());
			String c = foundMod.get("has_chemical_formula").toString();
			c = c.substring(1, c.length()-1);
			Composition comp = new Composition(c);
			double mass = comp.get_mass();
			
			return new Monosaccharide(name, mass, mono_mass, comp, count);
		}
		else
		{
			// FIXME error!
			return null;
		}
			
	}
	
	public Monosaccharide[] getMSList()
	{
		if (msList == null)
		{
			msList = new Monosaccharide[msCount];
			int i = 0;
			for(Monosaccharide m: monosaccharideCount.values())
			{
				for (int j = 0; j < m.getCount(); j++)
				{
					msList[i] = m;
					i++;
				}
			}
		}
		
		if (!msList[0].getName().equals("HexNAc") && ! msList[0].getName().equals("GlcNAc"))
		{
			int i = 1;
			while(!msList[i].getName().equals("HexNAc") && ! msList[i].getName().equals("GlcNAc"))
			{
				i++;
			}
			Monosaccharide m = msList[i];
			msList[i] = msList[0];
			msList[0] = m;
		}
		
		if (!msList[1].getName().equals("HexNAc") && ! msList[1].getName().equals("GlcNAc"))
		{
			int i = 2;
			while(!msList[i].getName().equals("HexNAc") && ! msList[i].getName().equals("GlcNAc"))
			{
				i++;
			}
			Monosaccharide m = msList[i];
			msList[i] = msList[1];
			msList[1] = m;
		}
		
		for (int j = 2; j < 5; j++)
		{
			if (!msList[j].getName().equals("Hex") && ! msList[j].getName().equals("Glc"))
			{
				int i = 5;
				while(!msList[i].getName().equals("Hex") && ! msList[i].getName().equals("Glc"))
				{
					i++;
				}
				Monosaccharide m = msList[i];
				msList[i] = msList[j];
				msList[j] = m;
			}
		}
			
		
		return msList;
	}
	
	public int getMSCount()
	{
		return msCount;
	}
	
	public int getPosition()
	{
		return position;
	}
	
	public int oxoniumCount()
	{
		return monosaccharideCount.size();
	}
	
	public Monosaccharide[] getUniqueMonosaccharides()
	{
		return monosaccharideCount.values().toArray(new Monosaccharide[monosaccharideCount.size()]);
	}
	
	/* This method is incomplete as we're not currently using IUPAC. 
	 * Preserved here bc getting the regex right was a headache
	public String monosaccharideFromIUPAC(String residue)
	{
		// match_dict = self.extract_pattern(monosaccharide_str) - find pattern from our dictionary
        // residue = self.build_residue(match_dict) - get the simple version of the residue
		
		String regex = "(:?\\((?<substituentPrefixPosition>[0-9\\?]+?)" +
                	   "(?<substituentPrefixName>[A-Za-z]+?)\\))?" +
                	   "(?<baseType>(?:[A-Z][a-z]{2}?|(:?[a-z]{3}[A-Z][a-z]{2})))" +
                	   "(?:(?<substituentPosition>\\d+?)?(?<substituentName>[A-Za-z]+?))?" +
                	   "(?<anomer>a|b|\\?|alpha|beta|\u03B1|\u03B2)" + 
                	   "(?<linkage>[0-9?/]+(:?->?|,)[0-9?/]+?)?";
		
		Pattern pattern = Pattern.compile(regex);
		Matcher matcher = pattern.matcher(residue);
		
		boolean found = matcher.find();
		
		if(found)
		{
			System.out.println("substituent_prefix_position: " + matcher.group(1));
		}
		
		return "";
	}
	*/
}
