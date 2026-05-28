package glyDIR;

import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import java.util.SortedMap;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.concurrent.CountDownLatch;
import java.util.stream.Collectors;

import umich.ms.datatypes.scan.IScan;
import umich.ms.fileio.exceptions.FileParsingException;
import umich.ms.util.Interval1D;
import umich.ms.util.IntervalST;

public class FragmentHillParser extends Thread
{
	private ArrayList<IntervalST.Node<Double, TreeMap<Integer, IScan>>> intervals;
	private ArrayList<IsotopicPattern> resMS1;
	private ArrayList<PairedSpectra> ps;
	private CountDownLatch latch;
	private int minScan;
	private int maxScan;
	private boolean useScanRange;
	
	public FragmentHillParser(ArrayList<IntervalST.Node<Double, TreeMap<Integer, IScan>>> intervals, 
							  ArrayList<IsotopicPattern> resMS1, CountDownLatch latch)
	{
		this.intervals = intervals;
		this.resMS1 = resMS1;
		this.latch = latch;
		ps = new ArrayList<PairedSpectra>();
	}
	
	public FragmentHillParser(ArrayList<IntervalST.Node<Double, TreeMap<Integer, IScan>>> intervals, 
			  ArrayList<IsotopicPattern> resMS1, CountDownLatch latch, int minScan, int maxScan)
	{
		this.intervals = intervals;
		this.resMS1 = resMS1;
		this.latch = latch;
		this.minScan = minScan;
		this.maxScan = maxScan;
		this.useScanRange = true;
		ps = new ArrayList<PairedSpectra>();
	}
	
	public ArrayList<PairedSpectra> getPS()
	{
		return ps;
	}

	private List<Hill> buildHillsMS2(TreeMap<Integer, IScan> num2scanMap, double ppm, double skips) throws FileParsingException
	{
		//SortedMap<Integer, IScan> scanMap = num2scanMap.subMap(15000, 20000);
		SortedMap<Integer, IScan> scanMap = num2scanMap;
		if (useScanRange)
			scanMap = scanMap.subMap(minScan, maxScan);
		
		IScan[] bundle = new IScan[scanMap.size()];
		
		int j = 0;
		for (Integer i : scanMap.keySet()) 
		{
			bundle[j] = scanMap.get(i);
			j++;
		}
		
		TreeSet<Hill> hills = GlyDIRMain.hillBuilder(bundle, ppm, skips);

		Set<Hill> temp = hills.stream().filter(h -> h.length() > 2).collect(Collectors.toSet());
		List<Hill> filteredHills = new ArrayList<Hill>(temp);
		
		return filteredHills;
	}
	
	@Override
	public void run() 
	{
		for (IntervalST.Node<Double, TreeMap<Integer, IScan>> node : intervals)
		{
			TreeMap<Integer, IScan> range = node.getValue();
			Interval1D<Double> interval = node.getInterval();
			
			// get the hills for this isolation window
			List<Hill> resMS2;
			try {
				resMS2 = buildHillsMS2(range, 2e-5, 0.13);		
				
				if (resMS2.size() > 0)
				{	
					System.out.printf("Isolation window %f - %f : %d results \n", interval.lo, interval.hi, resMS2.size());
					// get the paired features for this isolation window
					GlyDIRMain.pairAndAddFeatures(resMS1, resMS2, interval, ps, 0.1);
				}
			} catch (FileParsingException e) {
				// TODO Auto-generated catch block
				e.printStackTrace();
			}
		}
		latch.countDown();
	}
}
