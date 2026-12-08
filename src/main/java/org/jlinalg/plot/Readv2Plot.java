/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.plot;

import java.awt.Color;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.knowm.xchart.*;
import org.knowm.xchart.style.markers.SeriesMarkers;

/** READv2 pair P0 and its standard error, ordered by unnormalized P0. */
public final class Readv2Plot {
    private Readv2Plot() {}
    public record Point(String pair, double p0, double se) {}
    public static void save(Path path, List<Point> data, double[] cutoffs) throws IOException {
        var ordered = new ArrayList<>(data);
        ordered.sort(Comparator.comparingDouble(Point::p0));
        var labels = ordered.stream().map(Point::pair).toList();
        var chart = new CategoryChartBuilder().width(780 + 9 * labels.size()).height(660)
                .xAxisTitle("Pair of individuals").yAxisTitle("Unnormalized P0").build();
        chart.getStyler().setXAxisLabelRotation(90);
        chart.getStyler().setDefaultSeriesRenderStyle(CategorySeries.CategorySeriesRenderStyle.Scatter);
        chart.getStyler().setMarkerSize(5);
        var scores = chart.addSeries("Pair ± SE", labels, ordered.stream().map(Point::p0).toList(),
                ordered.stream().map(Point::se).toList());
        scores.setMarkerColor(new Color(31, 83, 119));
        String[] names = {"Second degree", "First degree", "Identical / twin"};
        for (int i = 0; i < names.length; i++) {
            var series = chart.addSeries(names[i], labels, Collections.nCopies(labels.size(), cutoffs[i]));
            series.setChartCategorySeriesRenderStyle(CategorySeries.CategorySeriesRenderStyle.Line);
            series.setMarker(SeriesMarkers.NONE);
        }
        new Plot(chart).save(path);
    }
}
