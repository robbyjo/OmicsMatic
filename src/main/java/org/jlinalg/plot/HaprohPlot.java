/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.plot;

import java.awt.Color;
import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import org.knowm.xchart.CategoryChartBuilder;

/** Stacked human ROH lengths by source hapROH classes, with observed and expected bars on the same scale. */
public final class HaprohPlot {
    private HaprohPlot() {}
    public record Bar(String label, double[] lengthsCm) {}
    public static void save(Path destination, List<Bar> bars, double yMax) throws IOException {
        var chart = new CategoryChartBuilder().width(420 + bars.size()*50).height(680)
                .title("Observed and expected runs of homozygosity").yAxisTitle("Total ROH length (cM)").build();
        chart.getStyler().setStacked(true);
        chart.getStyler().setXAxisLabelRotation(70);
        chart.getStyler().setXAxisTickMarkSpacingHint(15);
        chart.getStyler().setYAxisMin(0.0);
        chart.getStyler().setYAxisMax(yMax);
        chart.getStyler().setSeriesColors(new Color[]{new Color(0x313695),new Color(0xabd9e9),
                new Color(0xfee090),new Color(0xd7191c)});
        String[] labels = {"4–8 cM", "8–12 cM", "12–20 cM", ">20 cM"};
        var categories = bars.stream().map(Bar::label).toList();
        for (int i=0; i<labels.length; i++) {
            int category = i;
            chart.addSeries(labels[i], categories, bars.stream().map(b -> b.lengthsCm()[category]).toList());
        }
        new Plot(chart).save(destination);
    }
}
