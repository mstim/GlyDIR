package glyDIR;

import java.util.ArrayList;

public class TDAResults 
{
	ArrayList<ScoredSpectra> scores;
	
	public TDAResults(ArrayList<ScoredSpectra> scores)
	{
		this.scores = scores;
	}
	
	public double[] targetPepScore()
	{
		ArrayList<Double> x = new ArrayList<Double>();
		
		for(ScoredSpectra s : scores)
		{
			Score top = s.topScore();
			if (! top.isDecoyPep() && ! top.isDecoyGly() && top.getPepScore() > 1)
				x.add(top.getPepScore());
		}
		
		return x.stream().mapToDouble(Double::valueOf).toArray();
	}
	
	public double[] decoyPepScore()
	{
		ArrayList<Double> x = new ArrayList<Double>();
		
		for(ScoredSpectra s : scores)
		{
			Score top = s.topScore();
			if (top.isDecoyPep() && ! top.isDecoyGly() && top.getPepScore() > 1)
				x.add(top.getPepScore());
		}
		
		return x.stream().mapToDouble(Double::valueOf).toArray();
	}
	
	
	public double[] targetGlyScore()
	{
		ArrayList<Double> x = new ArrayList<Double>();
		
		for(ScoredSpectra s : scores)
		{
			Score top = s.topScore();
			if (! top.isDecoyPep() && ! top.isDecoyGly() && top.getGlyScore() > 1)
				x.add(top.getGlyScore());
		}
		
		return x.stream().mapToDouble(Double::valueOf).toArray();
	}
	
	public double[] decoyGlyScore()
	{
		ArrayList<Double> x = new ArrayList<Double>();
		
		for(ScoredSpectra s : scores)
		{
			Score top = s.topScore();
			if (! top.isDecoyPep() && top.isDecoyGly() && top.getGlyScore() > 1)
				x.add(top.getGlyScore());
		}
		
		return x.stream().mapToDouble(Double::valueOf).toArray();
	}
	
	public double[] targetGPScore()
	{
		ArrayList<Double> x = new ArrayList<Double>();
		
		for(ScoredSpectra s : scores)
		{
			Score top = s.topScore();
			if (! top.isDecoyPep() && ! top.isDecoyGly() && top.getGPScore() > 1)
				x.add(top.getGPScore());
		}
		
		return x.stream().mapToDouble(Double::valueOf).toArray();
	}
	
	public double[] decoyGPScore()
	{
		ArrayList<Double> x = new ArrayList<Double>();
		
		for(ScoredSpectra s : scores)
		{
			Score top = s.topScore();
			if (top.isDecoyPep() && top.isDecoyGly() && top.getGPScore() > 1)
				x.add(top.getGPScore());
		}
		
		return x.stream().mapToDouble(Double::valueOf).toArray();
	}
}
