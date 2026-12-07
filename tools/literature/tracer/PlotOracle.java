/* SPDX-License-Identifier: GPL-3.0-or-later */
// Compile or launch against the original Tracer 1.7.2 application JAR.
import dr.app.gui.chart.KDENumericalDensityPlot;
import dr.app.gui.chart.LinearAxis;
import dr.inference.trace.LogFileTraces;
import dr.math.distributions.NormalKDEDistribution;
import java.awt.Color;
import java.io.BufferedWriter;
import java.nio.file.*;
import java.util.*;
import tracer.traces.JTraceChart;

class PlotOracle {
    public static void main(String[] args) throws Exception {
        Path input=Path.of(args[0]), out=Path.of(args[3]);
        Files.createDirectory(out);
        var file=new LogFileTraces(input.getFileName().toString(),input.toFile());
        file.loadTraces();
        int index=file.getTraceIndex(args[1]);
        if(index < 0) throw new IllegalArgumentException("Unknown source parameter");
        List<Double> values=file.getValues(index);
        var raw=new JTraceChart(new LinearAxis(), new LinearAxis());
        raw.setUseSample(false);
        raw.addTrace(args[1],file.getBurnIn(),file.getStepSize(),values,Collections.emptyList(),Color.BLACK);
        var states=raw.getTraceStates(0);
        var rawValues=raw.getTraceValues(0);
        try(var writer=Files.newBufferedWriter(out.resolve("raw.tsv"))) {
            writer.write("state\tvalue\n");
            for(int i=0;i<states.size();i++)
                writer.write(states.get(i).longValue()+"\t"+rawValues.get(i)+"\n");
        }
        var kde=new NormalKDEDistribution(values.toArray(Double[]::new));
        try(var writer=Files.newBufferedWriter(out.resolve("at-native-grid.tsv"))) {
            writer.write("x\ty\n");
            for(String s:Files.readAllLines(Path.of(args[2]))) {
                double x=Double.parseDouble(s);
                writer.write(x+"\t"+kde.pdf(x)+"\n");
            }
        }
        var displayed=new KDENumericalDensityPlot(values);
        displayed.setRelativeDensity(false);
        var x=displayed.getXData();
        var y=displayed.getYData();
        try(var writer=Files.newBufferedWriter(out.resolve("displayed.tsv"))) {
            writer.write("x\ty\n");
            for(int i=0;i<x.getCount();i++) writer.write(x.get(i)+"\t"+y.get(i)+"\n");
        }
    }
}
