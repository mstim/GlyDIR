package glyDIR;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import org.apache.commons.math3.analysis.interpolation.LinearInterpolator;
import org.apache.commons.math3.analysis.polynomials.PolynomialSplineFunction;
import org.apache.commons.math3.stat.StatUtils;

import umich.ms.datatypes.scan.IScan;

public class Hill implements Comparable<Hill> {
	
	private double avgMZ = 0.0;
	private double startRT = 0.0;
	private double endRT = 0.0;
	private int lastIndex = 0;
	private double bsError = -1.0;
	private double bsMz = -1.0;
	private double totalInt = -1.0;
	private double minMzWindow = 0;
	private double maxMzWindow = 0;
	private int apexIdx;
	private double apexMZ = 0.0;
	
	private ArrayList<Integer> index = new ArrayList<Integer>();
	private ArrayList<Double> intensity = new ArrayList<Double>();
	private ArrayList<Double> mz = new ArrayList<Double>();
	private ArrayList<Double> smoothIntensity = new ArrayList<Double>();
	private ArrayList<IScan> scanIndex = new ArrayList<IScan>();
	private ArrayList<Double> rt = new ArrayList<Double>();
	
	private int n = 0;
	
	public Hill(IScan scan, int idx, double mz, double it, double minMzWindow, double maxMzWindow) 
	{
		avgMZ = mz;
		startRT = scan.getRt();
		endRT = startRT;
		lastIndex = scan.getNum();
		
		index.add(scan.getNum());
		intensity.add(it);
		this.mz.add(mz);
		this.minMzWindow = minMzWindow;
		this.maxMzWindow = maxMzWindow;
		
		scanIndex.add(scan);
		rt.add(scan.getRt());
		
		n = 1;
	}
	
	public Hill(ArrayList<Integer> index, ArrayList<Double> intensity, ArrayList<Double> mz, 
				ArrayList<IScan> scanIndex, ArrayList<Double> rt, double minMzWindow, double maxMzWindow)
	{
		this.index = index;
		this.intensity = intensity;
		this.mz = mz;
		this.scanIndex = scanIndex;
		this.rt = rt;
		this.minMzWindow = minMzWindow;
		this.maxMzWindow = maxMzWindow;
		
		computeAvgMz();
		
		startRT = rt.stream().mapToDouble(f->f).min().getAsDouble();
		endRT = rt.stream().mapToDouble(f->f).max().getAsDouble(); 
		
		lastIndex = index.get(index.size() - 1);
		
		n = index.size();
	}

	public double getMZ()
	{
		// based on the peaks in this hill
		// get the expected m/z 
		return avgMZ;
	}
	
	public int length()
	{
		return index.size();
	}
	
	public ArrayList<Integer> getIndex()
	{
		return index;
	}

	public ArrayList<Double> getMzList()
	{
		return mz;
	}
	
	public ArrayList<IScan> getScanIndex()
	{
		return scanIndex;
	}
	
	// try to merge the given m/z with the hill
	public void merge(double m, double inten, int scanID, IScan scan) 
	{
		// check scan level matches MS1/MS2
		// check intensity is sufficient
		if (! index.contains(scanID))
		{
			updateMZ(m);
			endRT = scan.getRt();
			
			lastIndex = scanID;
			index.add(scanID);
			
			intensity.add(inten);
			mz.add(m);
			
			scanIndex.add(scan);
			rt.add(scan.getRt());
			
			if (inten > apexInt())
				apexMZ = m;
			
			n++;
		}
	}
	
	public double apexMZ()
	{
		if (apexMZ == 0.0)
			return avgMZ;
		
		return apexMZ;
	}
	
	private void computeAvgMz()
	{
		avgMZ = mz.stream().mapToDouble(Double::doubleValue).average().getAsDouble();
	}
	
	// update the avg m/z of the hill
	private void updateMZ(double mz)
	{
		avgMZ = (avgMZ * n + mz) / (n+1);
	}
	
	public double apexRT()
	{
		if (smoothIntensity.isEmpty())
			smooth();

		int idx = 0;
		double max = -1;
		for (int i = 0; i < smoothIntensity.size(); i++)
		{
			if (smoothIntensity.get(i) > max)
			{
				idx = i;
				max = smoothIntensity.get(i);
			}				
		}
		apexIdx = scanIndex.get(idx).getNum();
		return scanIndex.get(idx).getRt();
	}
	
	public double startRT()
	{
		return startRT;
	}
	
	public double endRT()
	{
		return endRT;
	}
	
	public int lastIndex()
	{
		return lastIndex;
	}
	
	public double getError()
	{
		if (bsError < 0.0)
			calcTotal();
		return bsError;
	}
	
	public double minMzWindow()
	{
		return minMzWindow;
	}
	
	public double maxMzWindow()
	{
		return maxMzWindow;
	}
	
	public ArrayList<Double> getRT()
	{
		return rt;
	}
	
	public PolynomialSplineFunction rtInterpolation()
	{
		LinearInterpolator li = new LinearInterpolator();
		double[] dRT = new double[rt.size()];
		double[] dInt = new double[intensity.size()];
		
		if (dRT.length != dInt.length)
			System.err.println("Error! Mismatch in RT and intensity lengths in this hill!");
		
		for (int i = 0; i < dRT.length; i++)
		{
			dRT[i] = rt.get(i);
			dInt[i] = intensity.get(i);
		}
		
		return li.interpolate(dRT, dInt);
	}
	
	public void calcTotal()
	{
		double[] weightedMz = new double[mz.size()];
		for (int i = 0; i < weightedMz.length; i++)
		{
			weightedMz[i] = mz.get(i) * intensity.get(i);
		}
		
		int boots = 150;
		int chunkSize = Math.min(weightedMz.length, boots);
		double[] chunks = new double[boots];
		double errs = 0.0;
		
		Random random = new Random();
		
		double total = 0.0;
		
		for (int i = 0; i < boots; i++)
		{
			double avgwm = 0.0;
			double avgit = 0.0;
			
			for (int j = 0; j < chunkSize; j++)
			{
				int ii = random.nextInt(weightedMz.length);
				avgwm += weightedMz[ii];
				avgit += intensity.get(ii);
			}

			chunks[i] = avgwm/avgit;
			total += chunks[i];
		}
		
		double avg = total / boots;
		
		for (int i = 0; i < boots; i++)
		{
			// calculate the error for this chunk
			double residual = avg - (chunks[i]);
			errs += residual * residual;
		}
		
		bsMz = avg;
		bsError = Math.sqrt(errs / (boots-1));		
	}
	
	public ArrayList<Double> getIntensity()
	{
		return intensity;
	}
	
	public double getTotalIntensity()
	{
		if (totalInt < 0)
			totalInt = intensity.stream().mapToDouble(Double::doubleValue).sum();
		return totalInt;
	}
	
	public void smooth()
	{
		smoothIntensity = smoothMean(smoothMedian(intensity));
	}
	
	private ArrayList<Double> smoothMean(ArrayList<Double> x)
	{
		ArrayList<Double> out = new ArrayList<Double>();
		for (int i = 0; i < x.size(); i++)
		{
			int minInd = Math.max(0, i - 1);
			int maxInd = Math.min(x.size(), i + 1 + 1);
			double s = x.subList(minInd, maxInd).stream().mapToDouble(a -> a).sum();
			out.add(s/(maxInd - minInd));
		}

		return out;
	}
	
	private ArrayList<Double> smoothMedian(ArrayList<Double> x)
	{
		ArrayList<Double> out = new ArrayList<Double>();
		for (int i = 0; i < x.size(); i++)
		{
			int minInd = Math.max(0, i - 1);
			int maxInd = Math.min(x.size(), i + 1 + 1);
			
			double s = StatUtils.percentile(x.subList(minInd, maxInd).stream().mapToDouble(d -> d).toArray(), 50);

			out.add(s);
		}

		return out;
	}
	
	public double apexInt()
	{
		if (smoothIntensity.isEmpty())
			smooth();
		//int idx =  smoothIntensity.indexOf(smoothIntensity.stream().max(Double::compare).get());
		int idx = 0;
		double max = -1;
		for (int i = 0; i < smoothIntensity.size(); i++)
		{
			if (smoothIntensity.get(i) > max)
			{
				idx = i;
				max = smoothIntensity.get(i);
			}				
		}
		List<Double> ints = intensity.subList(Math.max(idx - 1, 0), Math.min(idx + 1, intensity.size()));
		return ints.stream().mapToDouble(a-> a).sum() / ints.size();
	}
	
	@Override
	public int compareTo(Hill other) 
	{
		return Double.compare(avgMZ, other.getMZ());
	}
	
	public int compareRT(Hill other)
	{
		return Double.compare(endRT, other.endRT);
	}
	
	public int getApexScan()
	{
		return apexIdx;
	}
	
	public ArrayList<Double> getSmoothIntensity()
	{
		if (smoothIntensity.isEmpty() || smoothIntensity.size() < n)
			smooth();
		
		return smoothIntensity;
	}
	
	@Override
	public boolean equals(Object obj)
	{
		if (obj == null)
			return false;
		
		if (obj.getClass() != this.getClass()) 
		{
            return false;
        }
		
		final Hill other = (Hill) obj;
		if (this.avgMZ != other.getMZ())
			return false;
		
		if (this.n != other.n)
			return false;
		
		if (! mz.equals(other.getMzList()))
			return false;
		
		if (! rt.equals(other.getRT()))
			return false;
		
		return true;
	}
}
