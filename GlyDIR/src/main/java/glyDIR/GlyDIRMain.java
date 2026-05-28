package glyDIR;

import java.io.BufferedWriter;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.FileWriter;
import java.io.IOException;
import java.io.PrintWriter;
import java.io.UnsupportedEncodingException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.SortedMap;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.concurrent.CountDownLatch;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;

import javax.json.Json;
import javax.json.JsonArray;
import javax.json.JsonReader;

import org.apache.commons.math3.analysis.interpolation.LinearInterpolator;
import org.apache.commons.math3.analysis.polynomials.PolynomialSplineFunction;
import org.apache.commons.math3.stat.correlation.PearsonsCorrelation;
import org.sqlite.SQLiteConnection;

import umich.ms.datatypes.LCMSDataSubset;
import umich.ms.datatypes.scan.IScan;
import umich.ms.datatypes.scan.StorageStrategy;
import umich.ms.datatypes.scancollection.impl.ScanCollectionDefault;
import umich.ms.datatypes.spectrum.ISpectrum;
import umich.ms.fileio.exceptions.FileParsingException;
import umich.ms.fileio.filetypes.mzml.MZMLFile;
import umich.ms.util.Interval1D;
import umich.ms.util.IntervalST;
import umich.ms.fileio.filetypes.mzidentml.MzIdentMLParser;
import umich.ms.fileio.filetypes.mzidentml.jaxb.standard.MzIdentMLType;


public class GlyDIRMain 
{
	static double C13C12_DIFF = 1.0033548378;
	static double S34S32_DIFF = 33.96786683 - 31.97207069;
	static double SULPHUR_SHIFT = 2 * C13C12_DIFF - S34S32_DIFF;
	static double ISOTOPE_PATTERN_DIFF = 1.00286864;
	
	public MZMLFile readMZML(String p) 
	{
		Path path = Paths.get(p);
		
		MZMLFile source = new MZMLFile(path.toString());
		return source;
	}
	
	/*
	 * Create hills
	 */	
	private static ArrayList<IsotopicPattern> buildHills(SortedMap<Integer, IScan> num2scanMap, double ppm, double skips) throws FileParsingException
	{
		SortedMap<Integer, IScan> scanMap = num2scanMap;
		IScan[] bundle = new IScan[scanMap.size()];
		
		int j = 0;
		for (Integer i : scanMap.keySet()) 
		{
			bundle[j] = scanMap.get(i);
			j++;
		}
		

		TreeSet<Hill> hills = hillBuilder(bundle, ppm, skips);
		System.out.println("Number of hills: " + hills.size());
		Set<Hill> temp = hills.stream().filter(h -> h.length() > 2).collect(Collectors.toSet());
		List<Hill> filteredHills = new ArrayList<Hill>(temp);
		System.out.println("Number of hills longer than 2: " + filteredHills.size());		
		
		
		HashMap<Integer, Set<Edge>> edgeMap = clusterHills(filteredHills);
		
		System.out.println("edgeMap size: " + edgeMap.size());
		
		// rip edges into clusters
		HashSet<Cluster> clusters = new HashSet<Cluster>();
		for (Integer i : edgeMap.keySet())
		{
			ArrayList<Edge> c = ripEdges(edgeMap, i);
			if (!c.isEmpty())
			{
				clusters.add(new Cluster(c, filteredHills));
			}
		}
		
		System.out.println("Built clusters: " + clusters.size());
		
		// clean up edgeMap to protect memory
		edgeMap.clear();
		edgeMap = null;
		System.gc();
		
		// deconvolve clusters		
		ArrayList<IsotopicPattern> results = new ArrayList<IsotopicPattern>();
		

		for (Cluster c : clusters)
		{			
			ArrayList<IsotopicPattern> decon = c.deconvolve();
			results.addAll(decon);
		}
		
		System.out.println("Deconvolved");
		
		return results;
	}
	
	private static ArrayList<Edge> ripEdges(HashMap<Integer, Set<Edge>> edgeMap, int i)
	{
		ArrayList<Edge> cluster = new ArrayList<Edge>();
		LinkedList<Integer> q = new LinkedList<Integer>();
		q.add(i);
		
		while(!q.isEmpty())
		{
			int j = q.pop();
			Set<Edge> edges = edgeMap.get(j);
			
			if (edges != null)
			{
				edgeMap.replace(j, null);
				
				for (Edge e : edges)
				{
					cluster.add(e);
					if (edgeMap.get(e.j) != null)
						q.add(e.j);
				}
			}
		}
		
		return cluster;
	}
	
	private static HashMap<Integer, Set<Edge>> clusterHills(List<Hill> hills)
	{
		Collections.sort(hills, Hill::compareRT); 
		
		// define a hash map that will map a hill to all the edges that tie it to other hills
		HashMap<Integer, Set<Edge>> edgeMap = new HashMap<Integer, Set<Edge>>(); 
		
		for (int i=0; i < hills.size(); i++)
		{
			Hill h = hills.get(i);
			int minScanIndex = h.getIndex().get(0);
			// define pair count here?
			
			for (int j = 0; j < i; j++)
			{
				Hill hj = hills.get(j);
				// skip to the last hill in the list where the end scan does not overlap the current start scan
				if (hj.lastIndex() < minScanIndex)
					continue;
				
				// check if we've calculated the pair count thing and if not, the current j is our min index for that calc
				
				double mdiff = Math.abs(h.getMZ() - hj.getMZ());
				double merror = Math.sqrt(h.getError() * h.getError() + hj.getError() * hj.getError());				
				
				if (mdiff <= C13C12_DIFF + Math.min(mdiff, merror))
				{

					int z = findCharge(mdiff, merror);
					if (z > 0) 
					{
						double corr = deisoCorrCalc(h, hj); 
						if (corr > 0.6)
						{
							// add edges
							if (!edgeMap.containsKey(i)) 
							{							
								edgeMap.put(i, new HashSet<Edge>());
							}
							if (!edgeMap.containsKey(j))
							{
								edgeMap.put(j, new HashSet<Edge>());
							}
							
							edgeMap.get(i).add(new Edge(i, j, z, corr));
							edgeMap.get(j).add(new Edge(j, i, z, corr));
						}
					}
				}				
			}			
		}
		
		return edgeMap;
	}
	
	private static int findCharge(double mDiff, double mError)
	{
		int minCharge = 1;
		int maxCharge = 12;
		
		for (int z = minCharge; z < maxCharge; z++)
		{
			double error = Math.sqrt(SULPHUR_SHIFT * SULPHUR_SHIFT / (z*z) + mError*mError);
			if (Math.abs(mDiff - ISOTOPE_PATTERN_DIFF / z) <= error)
				return z;
		}
		return -1;
	}
	
	/* 
	 * Build hills from a batch of centroided scans
	 * This is a threaded process (scan batches are independent sets)
	 * Return the hill list
	 */
	public static TreeSet<Hill> hillBuilder(IScan[] bundle, double ppm, double skips) throws FileParsingException
	{
		ArrayList<Hill> hills = new ArrayList<Hill>();
		TreeSet<Hill> rhills = new TreeSet<Hill>(); // finished hill list
		TreeSet<Hill> ahills = new TreeSet<Hill>(); // updated hill list with active hills
		
		//int ms = bundle[0].getMsLevel();

		for (IScan scan : bundle) 
		{
			int ms = scan.getMsLevel();
			ISpectrum spec = scan.getSpectrum();
			if (spec == null) 
			{
				continue;
			}
			
			double minMzWindow = scan.getScanMzWindowLower();
			double maxMzWindow = scan.getScanMzWindowUpper();
			
			
			double[] mz = spec.getMZs();
			double[] intensity = spec.getIntensities();
			
			int ih = 0; // index counter for hills
			int is = 0; // index counter for peaks in a spectrum
			
			int n = hills.size();
			ArrayList<Integer> pending = new ArrayList<Integer>();
			
			while (ih < n && is < mz.length)
			{
				Hill h = hills.get(ih);
				double m = mz[is];
				double it = intensity[is];
				
				if (Math.abs(m - 1324.5) < 0.2)
					System.out.print("");
				
				boolean inWindow = true;
				
				if (ms == 2 && (minMzWindow > h.maxMzWindow() || maxMzWindow < h.minMzWindow()))
					inWindow = false;
				
				// check against the current hill 
				if(Math.abs(h.apexMZ() - m)/m < ppm && inWindow) {
					if (it > 0.0)
						pending.add(is); // save the pair of hill and m/z
					// ih++; // is in original but i think we don't do that here in case there's a better match 
					is++;
				} 
				else 
				{ // did not match the current hill
					// clear out any pending matches to the current hill, picking the best one to save
					if (pending.size() > 0) 
					{
						bestMatch(h, pending, mz, intensity, scan);
						pending.clear();
					}
					
					if (m < h.apexMZ()) // if the hill has passed the current scan m/z, add a new hill
					{
						if (it > 0.0)
							ahills.add(new Hill(scan, is, m, it, minMzWindow, maxMzWindow)); 
						is++;
					} 
					else 
					{ // otherwise, check the remaining hills
						// check if current hill is within our skip tolerance
						if (scan.getRt() - h.endRT() < skips)
						{
							ahills.add(h);
						}
						else
						{
							// otherwise, save current hill as complete before we move on
							rhills.add(h);
						}
						
						ih++;
					}
				}
			}
			
			if (pending.size() > 0) 
			{
				ahills.add(bestMatch(hills.get(ih), pending, mz, intensity, scan));
			}
			
			// save remaining hills that weren't extended
			while (ih < n)
			{
				Hill h = hills.get(ih);
				if (Math.abs(scan.getRt() - h.endRT()) < skips) // keep looking to potentially continue this hill
					ahills.add(h);
				else 
					rhills.add(h);

				ih++;
			}
			
			// start new hills from remaining peaks
			while (is < mz.length)
			{
				double m = mz[is];
				double it = intensity[is];
				if (it > 0.0)
					ahills.add(new Hill(scan, is, m, it, minMzWindow, maxMzWindow));
				is++;
			}
			
			// save the list of active hills
			hills.clear();
			hills.addAll(ahills);

			ahills = new TreeSet<Hill>();
			
			// sort the active hills by m/z as this may have gotten jostled
			Collections.sort(hills);			
		}
		
		// add any ongoing hills to our final list
		for (Hill a : hills)
		{
			rhills.add(a);
		}
		
		TreeSet<Hill> out = splitHills(rhills);
		
		// return hills
		return out;
	}
	
	private static TreeSet<Hill> splitHills(TreeSet<Hill> hills)
	{
		TreeSet<Hill> sHills = new TreeSet<Hill>();
		
		for(Hill h : hills)
		{
			if (h.getMZ() > 1324.0 & h.getMZ() < 1325.7)
				System.out.print("");
			split(h, sHills);
		}
		
		return sHills;
	}
	
	private static void split(Hill h, TreeSet<Hill> out)
	{			
		ArrayList<Double> ints = h.getSmoothIntensity();
		
		// find local minima
		ArrayList<Integer> mins = findLocalMinima(ints);
		
		for (Integer i : mins)
		{
			double leftMax = maxFromRange(ints, 0, i);
			double rightMax = maxFromRange(ints, i+1, ints.size());
			double lowerMax = Math.min(leftMax, rightMax);
			
			if (lowerMax / ints.get(i) > 1.3)
			{
				Hill left = new Hill(new ArrayList<Integer>(h.getIndex().subList(0, i+1)), new ArrayList<Double>( h.getIntensity().subList(0, i+1)),
						new ArrayList<Double>(h.getMzList().subList(0,i+1)), new ArrayList<IScan>(h.getScanIndex().subList(0,i+1)),
						new ArrayList<Double>(h.getRT().subList(0, i+1)), h.minMzWindow(), h.maxMzWindow());
				
				Hill right = new Hill(new ArrayList<Integer>(h.getIndex().subList(i+1, ints.size())), new ArrayList<Double>( h.getIntensity().subList(i+1, ints.size())),
						new ArrayList<Double>(h.getMzList().subList(i+1, ints.size())), new ArrayList<IScan>(h.getScanIndex().subList(i+1, ints.size())),
						new ArrayList<Double>(h.getRT().subList(i+1, ints.size())), h.minMzWindow(), h.maxMzWindow());
				
				if (left.length() > 3)
					split(left, out);
				
				if (right.length() > 3)
				split(right, out);
				
				return;
			}
		}

		// should only be added if we've never split
		out.add(h);		
	}
	
	private static double maxFromRange(ArrayList<Double> a, int start, int end)
	{
		double d = Double.MIN_VALUE;
		
		for(int i = start; i < end; i++)
		{
			if (a.get(i) > d)
				d = a.get(i);
		}
		
		return d;
	}
	
	private static ArrayList<Integer> findLocalMinima(ArrayList<Double> ints)
	{
		ArrayList<Integer> mins = new ArrayList<Integer>();
		
		for (int i = 2; i < ints.size() - 2; i++)
		{
			int mindex = i-2;
			double minVal = ints.get(i-2);
			for (int j = i-1; j < i + 2; j++)
			{
				if(ints.get(j) < minVal)
				{
					mindex = j;
					minVal = ints.get(j);
				}
			}
			
			if (mindex == i)
				mins.add(i);
		}
		
		return mins;
	}
	
	private static Hill bestMatch(Hill h, ArrayList<Integer> p, double[] mz, double[] intensity, IScan scan) 
	{
		double minDiff = h.getMZ();
		int mindex = -1;
		double hmz = h.getMZ();
		
		// check which of the proposed hill extensions p best extends the hill, and add it
		for (Integer i : p) 
		{
			if (intensity[i] > 0.0 && Math.abs(mz[i] - hmz) < minDiff) 
			{
				mindex = i;
				minDiff = Math.abs(mz[i] - hmz);
			}
		}
		
		if (mindex > -1) 
			h.merge(mz[mindex], intensity[mindex], scan.getNum(), scan); 
		else
			System.out.println("Test! failed to extend hill");
		
		return h;
	}
	
	
	public static boolean checkOxonium(Hill h, double mass_accuracy)
	{
		double mass = h.getMZ();

		double HEXNAC =  204.08;
		double HEXHEXNAC = 366.14;
		
		
		
		if (Math.abs(mass - HEXNAC)/HEXNAC < mass_accuracy)
		{
			return true;
		}
		
		if (Math.abs(mass - HEXHEXNAC)/HEXHEXNAC < mass_accuracy)
		{
			return true;
		}
		
		return false; 
	}
	
	
	public static void pairAndAddFeatures(ArrayList<IsotopicPattern> precursors, List<Hill> fragments, Interval1D<Double> window, ArrayList<PairedSpectra> ps, double ppm)
	{
		for (IsotopicPattern p : precursors) 
		{
			if (p.apexMz < window.getLo() || p.apexMz > window.getHi())
				continue; // if we're outside the window, skip this precursor
			
			if (p.apexMz > 1323.0 && p.apexMz < 1325.5 && p.z == 4)
				System.out.print("");
			
			// get RT curve and approximate m/z
			double apexMZ = 0;
			double apexRT = 0;
			double apexInt = 0;
			
			int count = 0;
			// loop through the hill rt and intensity
			for (Hill h : p.hills)
			{
				
				if (h.apexInt() > apexInt)
				{
					apexRT = h.apexRT();
					apexInt = h.apexInt();
					apexMZ = h.getMZ();
				}
				
				count++;
			}


			PolynomialSplineFunction psf1 = p.rtCurve;
			
			TreeMap<Double, Hill> frags = new TreeMap<Double, Hill>();
			boolean hasOxonium = false;
			
			// for each of the fragment groups
			for (Hill fp : fragments)
			{
				if (checkOxonium(fp, ppm))
					System.out.print("");
				
				double fapexRT = fp.apexRT();
				
				PolynomialSplineFunction psf2 = fp.rtInterpolation();
				
				// get start and end times
				double start = Math.min(p.minRT, fp.startRT());
				double end = Math.max(p.maxRT, fp.endRT());				
				
				int n_points = (int)((end-start)*150);
				double interval = (end-start)/n_points;
				
				if (n_points <= 1)
					continue;
				
				double[] ms1_interp = new double[n_points];
				double[] ms2_interp = new double[n_points];
									
				
				for (int i = 0; i < n_points; i++)
				{
					double d = start + interval * i;
					
					if (psf1.isValidPoint(d))
						ms1_interp[i] = psf1.value(d);
					else 
						ms1_interp[i] = 0;
					
					if (psf2.isValidPoint(d))
						ms2_interp[i] = psf2.value(d);
					else 
						ms2_interp[i] = 0;
				}
				
				// pearson correlation between these interpolated curves
				PearsonsCorrelation pc = new PearsonsCorrelation();					
				double corr = pc.correlation(ms1_interp, ms2_interp);
				
				// check the RT difference between the apex intensities
				if (Math.abs(apexRT - fapexRT) < 0.39 && corr > 0.5)
				{
					// save the correlation 
					frags.put(corr, fp);
					hasOxonium = hasOxonium || checkOxonium(fp, ppm);
				}				
			
			}
			
			// select top 300 fragments from list
			List<Double> corrs = new ArrayList<Double>(frags.keySet());
			Collections.sort(corrs);
			corrs = corrs.subList(Math.max(corrs.size()-300, 0), corrs.size()); // ?	
			
			List<Hill> ms2 = new ArrayList<Hill>(); 
			for(Double d : corrs)
			{
				ms2.add(frags.get(d));
			}
			if (ms2.size() > 0 && hasOxonium)
			{
				Collections.sort(ms2);
				PairedSpectra pair = new PairedSpectra(p, ms2);
				ps.add(pair);
			}
		}
	}
	
	public static Connection loadTargets(String path) throws SQLException
	{
			// load GlycReSoft-style database containing Peptide information
			String url = "jdbc:sqlite:" + path;
			
			Connection hypothesis = DriverManager.getConnection(url);	
			
			return hypothesis;					
	}
	
	public static void main(String[] args) throws FileParsingException
	{	
		System.out.println("==========================================================================");
		System.out.println("====================  GlyDIR version 1.01 | Apr 2026  =====================");
	
		String mzmlPath = "";
		String hypothesisPath = "";
		String outPath = "";
		String acquisition = "DIA";
		int maxThreads = 4;
		int minScan = 0;
		int maxScan = Integer.MAX_VALUE;
		boolean useScanRange = false;
		
		for (int i = 0; i < args.length; i++)
		{
			String s = args[i];
			if (s.contains("="))
			{
				if (s.contains("out"))
				{
					outPath = args[i].split("=")[1];
				}
				else if (s.contains("maxThreads"))
				{
					maxThreads = Integer.parseInt(args[i].split("=")[1]);
				}
				else if (s.contains("acquisition"))
				{
					acquisition = args[i].split("=")[1];
				}
				else if(s.contains("minScan"))
				{
					minScan = Integer.parseInt(args[i].split("=")[1]);
					useScanRange = true;
				}
				else if(s.contains("maxScan"))
				{
					maxScan = Integer.parseInt(args[i].split("=")[1]);
					useScanRange = true;
				}
			}
			else if (s.matches(".*\\.[m][z][m|M][l|L]"))
			{
				mzmlPath = s;
			}
			else if (s.matches(".*\\.[d][b]") || s.matches(".*\\.database"))
			{
				hypothesisPath = s;
			}
		}
		
		if (outPath.equals(""))
		{
			outPath = mzmlPath.split("\\.")[0] + "-results.csv";
		}

	
		if (mzmlPath.equals("") || hypothesisPath.equals(""))
		{
			System.out.println("Incorrect number of arguments. Expects either a settings file or the mzML and hypothesis file.");
			System.out.println("Command with parameters file: java –jar –Xmx8G GlyDIR.jar params_file");
			System.out.println("Command with input files: java –jar –Xmx8G GlyDIR.jar mzML_file.mzML hypothesis_file.db");
			return;
		}
		

		Path path = Paths.get(mzmlPath);

		MZMLFile source = new MZMLFile(path.toString());

		ScanCollectionDefault scans = new ScanCollectionDefault();
		
		scans.setDefaultStorageStrategy(StorageStrategy.STRONG);
		scans.isAutoloadSpectra(true);
		scans.setDataSource(source);
		
		source.setNumThreadsForParsing(null);
		scans.loadData(LCMSDataSubset.MS1_WITH_SPECTRA);
		
		//TreeMap<Double, List<IScan>> rt2scanMap = scans.getMapRt2scan();
		TreeMap<Integer, IScan> num2scanMap = scans.getMapNum2scan();
		SortedMap<Integer, IScan> scanMap = num2scanMap;
		
		if (useScanRange)
			scanMap = num2scanMap.subMap(minScan, maxScan);
		
		ArrayList<IsotopicPattern> resMS1 = buildHills(scanMap, 1e-5, 0.13);
		
//		ArrayList<IsotopicPattern> test = new ArrayList<IsotopicPattern>();
//		for(IsotopicPattern p : resMS1)
//		{
//			double mz = p.apexMz;
//			if (mz > 1323.0 && mz < 1324.5)
//				test.add(p);
//		}
//		
//		resMS1 = test; // FIXME this is test code! 
//		
//		try {
//			String testout = "/Users/Ranial/Documents/Zaia_Lab/DIA_R_Implementation/test_output/16U_RT_curves.csv";
//			BufferedWriter writer = new BufferedWriter(new FileWriter(testout));
//			
//			writer.write("PatternID, HillID, ApexRT, Intensity, ApexMZ" + "\n");
//			
//			int i = 0;
//			for (IsotopicPattern p : test)
//			{
//				int j = 0;
//				for (Hill h : p.hills)
//				{
//					for (int k = 0; k < h.length(); k++)
//					{
//						writer.write(i + "," + j + "," + h.getRT().get(k) + "," + h.getSmoothIntensity().get(k) + "," + h.getMzList().get(k) );
//						writer.write("\n");
//					}
//					j++;
//				}
//				
//				i++;
//			}
//			
//			writer.close();
//		} catch (IOException e) {
//			// TODO Auto-generated catch block
//			e.printStackTrace();
//		}
		
		scans.unloadData(LCMSDataSubset.MS1_WITH_SPECTRA);
		scans.isAutoloadSpectra(true);
		scans.loadData(LCMSDataSubset.MS2_WITH_SPECTRA);
		
		ArrayList<PairedSpectra> ps = new ArrayList<PairedSpectra>();		
		
		if (acquisition.equals("DIA"))
		{
			TreeMap<Integer, IntervalST<Double, TreeMap<Integer, IScan>>> ms2_scans = scans.getMapMsLevel2rangeGroups();			
			
			for (Map.Entry<Integer, IntervalST<Double, TreeMap<Integer, IScan>>> entry : ms2_scans.entrySet())
			{
				
				IntervalST<Double, TreeMap<Integer, IScan>> rangeMap = entry.getValue();
				
				ArrayList<IntervalST.Node<Double, TreeMap<Integer, IScan>>> partition = new ArrayList<IntervalST.Node<Double, TreeMap<Integer, IScan>>>();
				int ptSize = rangeMap.size() / maxThreads + 1; 
	
				CountDownLatch deconLatch = new CountDownLatch(maxThreads);
				ArrayList<FragmentHillParser> fg = new ArrayList<FragmentHillParser>();
				
				for(IntervalST.Node<Double, TreeMap<Integer, IScan>> node : rangeMap)
				{
					partition.add(node);
					if (partition.size() > ptSize)
					{
						// pass it to a runnable and start processing
						FragmentHillParser f = (useScanRange ? new FragmentHillParser(partition, resMS1, deconLatch, minScan, maxScan) : new FragmentHillParser(partition, resMS1, deconLatch));
						fg.add(f);
						f.start();
						partition = new ArrayList<IntervalST.Node<Double, TreeMap<Integer, IScan>>>();
					}
				}
				
				// create the final runnable and start it
				if (fg.size() < maxThreads)
				{
					FragmentHillParser f = (useScanRange ? new FragmentHillParser(partition, resMS1, deconLatch, minScan, maxScan) : new FragmentHillParser(partition, resMS1, deconLatch));
					fg.add(f);
					f.start();
				}
				
				// wait
				try {
					deconLatch.await();
				} catch (InterruptedException e) {
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
				
				// collect results into ps array
				for (FragmentHillParser fp : fg)
				{
					ps.addAll(fp.getPS());
				}		
			}
		}
		else if (acquisition.equals("DDA"))
		{
			TreeMap<Integer, IScan> ms2scanMap = scans.getMapNum2scan();
			scanMap = ms2scanMap;
			
			if (useScanRange)
				scanMap = ms2scanMap.subMap(minScan, maxScan);
			
			for (Integer i : scanMap.keySet()) 
			{
				List<Hill> ms2Hills = new ArrayList<Hill>();
				IScan scan = scanMap.get(i);
				ISpectrum spec = scan.getSpectrum();
				if (spec == null) 
				{
					continue;
				}
				
				double[] mz = spec.getMZs();
				double[] intensity = spec.getIntensities();
				
				double minMzWindow = scan.getPrecursor().getMzRangeStart();
				double maxMzWindow = scan.getPrecursor().getMzRangeEnd();
				
				
				boolean hasOxonium = false;
				for (int j=0; j < mz.length; j++)
				{					
					Hill h = new Hill(scan, i, mz[j], intensity[j], minMzWindow, maxMzWindow);
					ms2Hills.add(h);	
					hasOxonium = hasOxonium || checkOxonium(h, 0.2);
				}
				
				for (IsotopicPattern p : resMS1)
				{
					if (hasOxonium && scan.getRt() < p.maxRT && scan.getRt() > p.minRT && (minMzWindow < p.apexMz && maxMzWindow > p.apexMz))
					{
						PairedSpectra pair = new PairedSpectra(p, ms2Hills);
						ps.add(pair);
					}
				}
			}	
		}
		else
		{
			System.err.println("ERROR: Unknown acquisition type: " + acquisition);
			return;
		}
		
		String targetFile = hypothesisPath;
		Connection hypothesis = null;
		try 
		{
			hypothesis = loadTargets(targetFile);
		} 
		catch(SQLException e)
		{
			e.printStackTrace();	
		}		
		
		double mass_accuracy = 0.02;
		System.out.printf("Number of pairs: %d \n", ps.size());	
		
		ArrayList<ScoredSpectra> results = new ArrayList<ScoredSpectra>();
		

		int portion = (int)((1.0/maxThreads) * ps.size() + 1);
		ArrayList<GlycopeptideScorer> scoresList = new ArrayList<GlycopeptideScorer>();
		CountDownLatch latch = new CountDownLatch(maxThreads);
		
		for (int i = 0; i < maxThreads; i++)
		{			
			ArrayList<PairedSpectra> psPartition = new ArrayList<PairedSpectra>(ps.subList(i*portion, Math.min((i+1) * portion, ps.size())));
			GlycopeptideScorer gpScore = new GlycopeptideScorer(hypothesis, psPartition, mass_accuracy, latch);
			scoresList.add(gpScore);
			
			gpScore.start();
		}
		
		// when threads have finished, collect results
		try {
			latch.await();
		} catch (InterruptedException e) {
			// TODO Auto-generated catch block
			e.printStackTrace();
		}
		
		for (GlycopeptideScorer gpScore : scoresList)
		{
			results.addAll(gpScore.getResults());
		}
		
		FalseDiscoveryRate.calcFDR(results);
		
		int maxLength = 0;
		int minLength = Integer.MAX_VALUE;
		int sum = 0;
		
		String score_header = "Scan Number, Glycopeptide, Protein, Total Intensity, Neutral Mass, Precursor Mass, Start RT, End RT, total_score, peptide_coverage, glycan_coverage, binomial_coverage,"
				+ "peptide decoy, glycan decoy, pep_fdr, gly_fdr, gp_fdr, q_value";
		
		Path output = Paths.get(outPath);
		
		try {
			BufferedWriter writer = new BufferedWriter(new FileWriter(output.toFile()));
			
			writer.write(score_header + "\n");
			
			for (ScoredSpectra s : results)
			{
				writer.write(s.toString());
				
				int len = s.scores.size();
				if (len > maxLength)
					maxLength = len;
				if (len < minLength)
					minLength = len;
				sum += len;
			}
			
			writer.close();
		} catch (IOException e) {
			// TODO Auto-generated catch block
			e.printStackTrace();
		}
		
		System.out.printf("Max: %d \t Min: %d \t Average: %f", maxLength, minLength, ((double)sum)/results.size());
	}
	
	public static class Edge
	{
		public int i; 
		public int j; 
		public int z;
		public double corr;
		
		public Edge(int i, int j, int z, double corr)
		{
			this.i = i;
			this.j = j;
			this.z = z;
			this.corr = corr;
		}
	}
	
	// FIXME move this to a util class, called by Cluster and Hill
	public static double deisoCorrCalc(Hill x, Hill y)
	{
		ArrayList<Integer> ixs = x.getIndex();
		ArrayList<Integer> iys = y.getIndex();
		
		ArrayList<Double> xs = x.getIntensity();
		ArrayList<Double> ys = y.getIntensity();
		
		int ix = 0;
		int iy = 0;
		double xx = 0.0;
		double xy = 0.0;
		double yy = 0.0;
		int overlap = 0;
		
		while (ix < ixs.size() && iy < iys.size())
		{
			int scanx = ixs.get(ix);
			int scany = iys.get(iy);
			double wx = xs.get(ix);
			double wy = ys.get(iy);
			if (scanx == scany) 
			{
				xy += wx * wy;
				overlap += 1;
			}
			
			if (scanx < scany) 
			{
				xx += wx * wx;
				ix += 1;
			}
			
			if (scanx >= scany)
			{
				yy += wy * wy;
				iy += 1;
			}			
		}
		
		while (ix < ixs.size())
		{
			double wx = xs.get(ix);
			xx += wx * wx;
			ix += 1;
		}
		
		while (iy < iys.size())
		{
			double wy = ys.get(iy);
			yy += wy * wy;
			iy += 1;
		}
		
		double denom = xx * yy;
		if (denom > 0.0) 
			return xy / Math.sqrt(denom);
		else 
			return 0.0;
	}
}


