package glyDIR;

import java.io.InputStreamReader;
import javax.json.Json;
import javax.json.JsonArray;
import javax.json.JsonReader;

public class ModificationConstants 
{
	final static String DATA_FILE = "/ProteinProspectorModifications-for_gly2.csv";
	final static String JSON_FILE = "/unimod.json";
	
	static JsonArray modObjects;
	
	static double glycan_core = 1216.422863; // https://github.com/mobiusklein/glycopeptidepy/blob/master/src/glycopeptidepy/structure/modification/data/unimod.json#L4127C38-L4127C49
	
	static
	{			
		JsonReader jsonReader = Json.createReader(new InputStreamReader(CompositionConstants.class.getResourceAsStream(JSON_FILE)));
		
		modObjects = jsonReader.readArray();
	}
}
