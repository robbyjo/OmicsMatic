/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import javax.imageio.ImageIO;
import org.knowm.xchart.*;
import org.knowm.xchart.style.markers.SeriesMarkers;
import static org.jlinalg.cli.SeabornEstimates.*;

/** Render the same numerical layers that are written to the output tables. */
final class SeabornFigure {
    private SeabornFigure() {}
    private static final Color[] PALETTE = {
        new Color(0x4c72b0), new Color(0xdd8452), new Color(0x55a868), new Color(0xc44e52),
        new Color(0x8172b3), new Color(0x937860), new Color(0xda8bc3), new Color(0x8c8c8c),
        new Color(0xccb974), new Color(0x64b5cd)
    };

    static void facets(Path directory, List<String> labels, int wrap) throws IOException {
        int columns = Math.min(Math.min(wrap, labels.size()),24);
        int capacity = (24 / columns) * columns;
        for (int start=0; start<labels.size(); start+=capacity) {
            int count = Math.min(capacity,labels.size()-start);
            int rows = (count+columns-1)/columns;
            BufferedImage image = new BufferedImage(480*columns,352*rows,BufferedImage.TYPE_INT_RGB);
            Graphics2D g = image.createGraphics();
            try {
                g.setColor(Color.WHITE); g.fillRect(0,0,image.getWidth(),image.getHeight());
                g.setRenderingHint(java.awt.RenderingHints.KEY_INTERPOLATION,java.awt.RenderingHints.VALUE_INTERPOLATION_BILINEAR);
                g.setRenderingHint(java.awt.RenderingHints.KEY_TEXT_ANTIALIASING,java.awt.RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
                g.setFont(g.getFont().deriveFont(java.awt.Font.BOLD,16f));
                for (int j=0;j<count;j++) {
                    int ox=(j%columns)*480, oy=(j/columns)*352;
                    g.setColor(Color.DARK_GRAY); g.drawString(labels.get(start+j),ox+20,oy+22);
                    Path panel=directory.resolve(String.format(Locale.ROOT,"panel-%04d/figure.png",start+j+1));
                    g.drawImage(ImageIO.read(panel.toFile()),ox,oy+29,480,320,null);
                }
            } finally { g.dispose(); }
            int page = start/capacity+1;
            Path target=directory.resolve(page==1?"figure.png":String.format(Locale.ROOT,"figure-%03d.png",page));
            ImageIO.write(image,"png",target.toFile());
        }
    }

    static void write(Path file, String operation, String xLabel, String yLabel, boolean hue,
                      boolean fill, Map<String,List<Point>> groups, Map<String,Curve> curves, List<String> paletteOrder) throws IOException {
        XYChart chart = new XYChartBuilder().width(960).height(640).xAxisTitle(xLabel).yAxisTitle(yLabel).build();
        chart.getStyler().setMarkerSize(6);
        chart.getStyler().setLegendVisible(hue);
        chart.getStyler().setPlotBackgroundColor(new Color(0xf6f6f7));
        chart.getStyler().setChartBackgroundColor(Color.WHITE);
        boolean densities = operation.equals("kdeplot");
        int i = 0;
        for (var entry : groups.entrySet()) {
            String label = entry.getKey();
            Color color = PALETTE[paletteOrder.indexOf(label) % PALETTE.length];
            Curve curve = curves.get(label);
            if (curve != null && (curve.low() != null || (densities && fill))) {
                double[] lower = curve.low() == null ? new double[curve.x().length] : curve.low();
                double[] upper = curve.high() == null ? curve.y() : curve.high();
                int n = curve.x().length;
                double[] px = new double[2*n], py = new double[2*n];
                for (int j=0;j<n;j++) {
                    px[j] = px[2*n-1-j] = curve.x()[j];
                    py[j] = lower[j]; py[2*n-1-j] = upper[j];
                }
                var band = chart.addSeries("interval-"+i, px, py);
                band.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.PolygonArea);
                band.setMarker(SeriesMarkers.NONE);
                Color tint = new Color(color.getRed(), color.getGreen(), color.getBlue(), 50);
                band.setFillColor(tint); band.setLineColor(tint); band.setShowInLegend(false);
            }
            if (!densities) {
                var data = entry.getValue();
                var points = chart.addSeries("points-"+i, data.stream().mapToDouble(Point::x).toArray(),
                        data.stream().mapToDouble(Point::y).toArray());
                points.setLabel(hue ? label : yLabel); points.setMarkerColor(color);
                points.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.Scatter);
                points.setMarker(SeriesMarkers.CIRCLE);
            }
            if (curve != null) {
                var line = chart.addSeries("line-"+i, curve.x(), curve.y());
                line.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.Line);
                line.setMarker(SeriesMarkers.NONE); line.setLineColor(color); line.setLabel(hue ? label : yLabel);
                line.setShowInLegend(densities && hue);
            }
            i++;
        }
        if (densities && curves.isEmpty()) {
            BufferedImage empty = new BufferedImage(960,640,BufferedImage.TYPE_INT_RGB);
            Graphics2D g = empty.createGraphics();
            try {
                g.setColor(Color.WHITE); g.fillRect(0,0,960,640);
                g.setColor(Color.DARK_GRAY); g.setFont(g.getFont().deriveFont(18f));
                g.drawString("Density unavailable for the selected observations",40,90);
            } finally { g.dispose(); }
            ImageIO.write(empty,"png",file.toFile());
        } else {
            ImageIO.write(BitmapEncoder.getBufferedImage(chart),"png",file.toFile());
        }
    }
}
