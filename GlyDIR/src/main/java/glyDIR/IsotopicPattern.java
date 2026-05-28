package glyDIR;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import org.apache.commons.math3.analysis.interpolation.LinearInterpolator;
import org.apache.commons.math3.analysis.polynomials.PolynomialSplineFunction;
import org.apache.commons.math3.stat.correlation.PearsonsCorrelation;

public class IsotopicPattern implements Comparable<IsotopicPattern> {

	List<Hill> hills;
	int z;
	double averagineCorr;
	int offset;
	int mostAbundantNbr;
	double minMzWindow;
	double maxMzWindow;
	double mass;
	double totalIntensity;
	PolynomialSplineFunction rtCurve;
	double minRT;
	double maxRT;
	double apexMz;
	double apexRT;
	double apexInt;
	final double PROTON_MASS = 1.0072765;
	int apexScan;
	
	public IsotopicPattern(List<Hill> hills, int z, double averagineCorr, int offset,
							int mostAbundantNbr, double minMzWindow, double maxMzWindow)
	{
		this.hills = hills;
		this.z = z;
		this.averagineCorr = averagineCorr;
		this.offset = offset;
		this.mostAbundantNbr = mostAbundantNbr;
		this.minMzWindow = minMzWindow;
		this.maxMzWindow = maxMzWindow;
		this.totalIntensity = calcIntensity();
		calcApex();
		rtInterpolation();
	}
	
	private void calcApex()
	{
		// get RT curve and approximate m/z
		double avgMz = 0;
		
		int count = 0;
		// loop through the hill rt and intensity
		for (Hill h : hills)
		{
			avgMz += h.getMZ();
			
			if (h.apexInt() > apexInt)
			{
				apexRT = h.apexRT();
				apexInt = h.apexInt();
				apexMz = h.getMZ();
				apexScan = h.getApexScan();
			}
			
			count++;
		}
		
		avgMz /= count;
		this.mass = avgMz;
	}
	
	private double calcIntensity()
	{
		double sum = 0.0; 
		for (Hill h : hills)
			sum += h.getTotalIntensity();
		
		return sum;
	}
	
	private void rtInterpolation()
	{
		LinearInterpolator li = new LinearInterpolator();
		TreeMap<Double, Double> rtCurve = new TreeMap<Double, Double>();
		for (Hill h : hills)
		{
			ArrayList<Double> hillRT = h.getRT();
			ArrayList<Double> hillInt = h.getIntensity();
			
			for (int index = 0; index < hillRT.size(); index++)
			{
				if (rtCurve.containsKey(hillRT.get(index)))
				{
					double i = rtCurve.get(hillRT.get(index)) + hillInt.get(index);
					rtCurve.replace(hillRT.get(index), i);
				}
				else
				{
					rtCurve.put(hillRT.get(index), hillInt.get(index));
				}
			}
		}
		

		int count = 0;	
		double[] rt = new double[rtCurve.size()];
		double[] intensity = new double[rtCurve.size()];
		
		if (rtCurve.size() == 1)
		{
			rt = new double[rtCurve.size() + 2];
			rt[0] = rtCurve.firstKey() - 1e-5;
			rt[2] = rtCurve.firstKey() + 1e-5;
			intensity = new double[rtCurve.size() + 2];
			count = 1; // if we've only got one RT point then code it as a peak with no surrounding evidence
					   // eg first and last points are 0 intensity with a slight RT shift
		}
		
		for (Map.Entry<Double, Double> node : rtCurve.entrySet())
		{	
			rt[count] = node.getKey();
			intensity[count] = node.getValue();
			
			count++;
		}

		PolynomialSplineFunction psf = li.interpolate(rt, intensity);
		
		this.rtCurve = psf;
		this.maxRT = rt[rt.length - 1];
		this.minRT = rt[0];		
	}
	
	public double neutralMass()
	{
		return (apexMz * Math.abs(z)) - (z * PROTON_MASS);
	}

	@Override
	public int compareTo(IsotopicPattern arg0) {		
		return this.mass <= arg0.mass ? -1 : 1;
	}
	
	public int getApexScan()
	{
		return apexScan;
	}
}
