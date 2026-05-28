package glyDIR;

import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.InputStreamReader;

import javax.json.Json;
import javax.json.JsonArray;
import javax.json.JsonObject;
import javax.json.JsonReader;

public class MonosaccharideConstants 
{
	final static String JSON_FILE = "/mono.obo.json";
	
	static JsonObject modObject;
	
	static double glycan_core = 1216.422863; // https://github.com/mobiusklein/glycopeptidepy/blob/master/src/glycopeptidepy/structure/modification/data/unimod.json#L4127C38-L4127C49
	
	static
	{			
		JsonReader jsonReader = Json.createReader(new InputStreamReader(CompositionConstants.class.getResourceAsStream(JSON_FILE)));
		
		modObject = jsonReader.readObject();	
		
	}
}
