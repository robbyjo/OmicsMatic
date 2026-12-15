/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;

final class MatplotlibNativeFigure {
    static String escape(String text) throws IOException {
        if (text.codePoints().anyMatch(c -> c < 32 && c != 9 && c != 10 && c != 13
                || c >= 0xD800 && c <= 0xDFFF || c == 0xFFFE || c == 0xFFFF))
            throw new IOException("Labels and titles must use valid XML characters");
        return GgdistFigure.xml(text);
    }
    private MatplotlibNativeFigure() {}
    // Kenneth Moreland's cool-warm map, using the 33 RGB anchors distributed with Matplotlib 3.8.4.
    // https://github.com/matplotlib/matplotlib/blob/v3.8.4/lib/matplotlib/_cm.py
    private static final double[][] STOPS={
        {0.2298057, 0.298717966, 0.753683153},
        {0.26623388, 0.353094838, 0.801466763},
        {0.30386891, 0.406535296, 0.84495867},
        {0.342804478, 0.458757618, 0.883725899},
        {0.38301334, 0.50941904, 0.917387822},
        {0.424369608, 0.558148092, 0.945619588},
        {0.46666708, 0.604562568, 0.968154911},
        {0.509635204, 0.648280772, 0.98478814},
        {0.552953156, 0.688929332, 0.995375608},
        {0.596262162, 0.726149107, 0.999836203},
        {0.639176211, 0.759599947, 0.998151185},
        {0.681291281, 0.788964712, 0.990363227},
        {0.722193294, 0.813952739, 0.976574709},
        {0.761464949, 0.834302879, 0.956945269},
        {0.798691636, 0.849786142, 0.931688648},
        {0.833466556, 0.860207984, 0.901068838},
        {0.865395197, 0.86541021, 0.865395561},
        {0.897787179, 0.848937047, 0.820880546},
        {0.924127593, 0.827384882, 0.774508472},
        {0.944468518, 0.800927443, 0.726736146},
        {0.958852946, 0.769767752, 0.678007945},
        {0.96732803, 0.734132809, 0.628751763},
        {0.969954137, 0.694266682, 0.579375448},
        {0.966811177, 0.650421156, 0.530263762},
        {0.958003065, 0.602842431, 0.481775914},
        {0.943660866, 0.551750968, 0.434243684},
        {0.923944917, 0.49730856, 0.387970225},
        {0.89904617, 0.439559467, 0.343229596},
        {0.869186849, 0.378313092, 0.300267182},
        {0.834620542, 0.312874446, 0.259301199},
        {0.795631745, 0.24128379, 0.220525627},
        {0.752534934, 0.157246067, 0.184115123},
        {0.705673158, 0.01555616, 0.150232812},
    };
    static double[] coolwarm(double cosine) {
        int index=Math.min(255,(int)(256*((cosine+1)/2)));
        double x=(index/255.0)*32;
        int left=Math.min(31,(int)x);
        double[] rgb=new double[3];
        for (int c=0;c<3;c++) rgb[c]=STOPS[left][c]+(x-left)*(STOPS[left+1][c]-STOPS[left][c]);
        return rgb;
    }
    static String hex(double[] rgb) {
        return String.format(Locale.ROOT,"#%02x%02x%02x",(int)Math.rint(255*rgb[0]),
                (int)Math.rint(255*rgb[1]),(int)Math.rint(255*rgb[2]));
    }
    private static double y(double value) {return 172-126*value;}

    static void draw(Path dest,List<MatplotlibNativeConcordance.Bar> bars,boolean all) throws IOException {
        final int step=22, left=64, plotWidth=step*bars.size(), width=Math.max(510,left+plotWidth+28);
        final double bottom=all?y(-1.3):y(-1);
        int labelSpace=bars.stream().mapToInt(b->b.gene().name().length()).max().orElse(0)*8+18;
        int height=(int)bottom+labelSpace+70;
        try (var w=Files.newBufferedWriter(dest)) {
            w.write("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 "+width+" "+height+
                    "\" font-family=\"sans-serif\" font-size=\"12\"><title>Spatial expression profile concordance</title>\n");
            w.write("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>");
            w.write("<text x=\"12\" y=\"18\">Centered cosine similarity</text>\n");
            for (double tick : new double[]{-1,-0.5,0,0.5,1}) {
                double pos=y(tick);
                w.write("<path d=\"M"+left+" "+pos+"h"+plotWidth+"\" stroke=\""+(tick==0?"#777":"#ddd")+"\"/>");
                w.write("<text x=\""+(left-8)+"\" y=\""+(pos+4)+"\" text-anchor=\"end\">"+tick+"</text>\n");
            }
            if (all) {
                w.write("<text x=\""+(left-8)+"\" y=\""+(y(-1.1)+4)+"\" text-anchor=\"end\">Bin</text>");
                w.write("<text x=\""+(left-8)+"\" y=\""+(y(-1.3)+4)+"\" text-anchor=\"end\">Age</text>");
            }
            for (var bar : bars) {
                double x=left+step*(0.5+bar.x()), top=Math.min(y(0),y(bar.cosine()));
                w.write("<rect x=\""+(x-step*.4)+"\" y=\""+top+"\" width=\""+(.8*step)+
                        "\" height=\""+Math.abs(y(bar.cosine())-y(0))+"\" fill=\""+hex(bar.rgb())+"\">");
                w.write("<title>"+escape(bar.gene().name())+" "+bar.cosine()+"</title></rect>\n");
                for (var marker : bar.markers()) if (marker.diameter()>0) {
                    // SVG viewBox units use CSS pixels; Matplotlib marker diameters are typographic points.
                    w.write("<circle cx=\""+x+"\" cy=\""+y(marker.y())+"\" r=\""+(marker.diameter()*2/3)+
                            "\" fill=\"white\" stroke=\"black\"><title>"+marker.kind()+" adjusted P "+
                            marker.p()+"</title></circle>\n");
                }
                w.write("<text transform=\"translate("+x+","+(bottom+14)+") rotate(-90)\" text-anchor=\"end\" "+
                        "font-style=\"italic\">"+escape(bar.gene().name())+"</text>\n");
            }
            w.write("<text x=\"12\" y=\""+(height-34)+"\">Circles at zero show the age-by-bin interaction.</text>");
            w.write("<text x=\"12\" y=\""+(height-14)+"\">Larger circles mark adjusted P ≤ 0.05, 0.01 and 0.001 in order.</text></svg>\n");
        }
    }
}
