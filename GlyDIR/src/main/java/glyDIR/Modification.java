package glyDIR;

import javax.json.JsonArray;
import javax.json.JsonObject;
import javax.json.JsonValue;



public class Modification {

	private String name;
	private double mass;
	private Composition composition;
	private JsonObject modJson;
	// private ModificationRule rule;
	
	
	public Modification(String name) 
	{		
		this.name = name;
		initFromName(name);
	}
	
	private void initFromName(String name)
	{
		JsonObject foundMod = null; 
		boolean found = false;
		
		// check for other modifications such as N-Glycosylation
		if (name.equals("N-Glycosylation"))
		{
			name = "HexNAc";
		}
		
		for (int i = 0; i < ModificationConstants.modObjects.size(); i++)
		{
			JsonObject mod = ModificationConstants.modObjects.getJsonObject(i);
			
			// does the name or the alt names match the given name?
			if (name.equals(mod.getString("title")))
			{
				found = true;
			}
			else
			{
				JsonArray alts = mod.getJsonArray("alt_names");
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
			modJson = foundMod;
			mass = Double.parseDouble(modJson.get("avge_mass").toString());
			// TODO we can parse composition also
		}
			
	}

	public String getName() 
	{
		return name;
	}
	
	public double getMass()
	{
		return mass;
	}

}
