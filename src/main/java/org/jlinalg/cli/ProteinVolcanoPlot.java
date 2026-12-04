/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.*;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import javax.imageio.ImageIO;

final class ProteinVolcanoPlot {
    record Point(double logFold, double p) { }

    static void write(List<Point> points,Path output) throws IOException {
        double xrange=Math.max(1,points.stream().mapToDouble(v->Math.abs(v.logFold())).max().orElse(1));
        double ymax=Math.max(2,Math.ceil(points.stream().filter(v->v.p()>0)
                .mapToDouble(v->-Math.log10(v.p())).max().orElse(2)));
        int left=105,top=64,width=820,height=470,bottom=top+height;
        BufferedImage image=new BufferedImage(980,670,BufferedImage.TYPE_INT_RGB);
        Graphics2D g=image.createGraphics();
        try {
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING,RenderingHints.VALUE_ANTIALIAS_ON);
            g.setColor(Color.WHITE);g.fillRect(0,0,image.getWidth(),image.getHeight());
            g.setColor(Color.BLACK);g.setFont(new Font("SansSerif",Font.BOLD,21));
            g.drawString("Protein abundance comparison",left,36);
            g.setFont(new Font("SansSerif",Font.PLAIN,15));
            for(int i=0;i<=4;i++) {
                int px=left+i*width/4, py=bottom-i*height/4;
                g.setColor(new Color(225,228,231));g.drawLine(left,py,left+width,py);
                g.setColor(Color.DARK_GRAY);
                g.drawString(String.format(Locale.ROOT,"%.3g",xrange*(i/2.0-1)),px-17,bottom+22);
                g.drawString(String.format(Locale.ROOT,"%.3g",ymax*(i/4.0)),left-58,py+5);
            }
            int threshold=bottom-(int)Math.round(-Math.log10(0.05)/ymax*height);
            g.setColor(new Color(103,115,125));g.drawLine(left,threshold,left+width,threshold);
            for(Point pt:points) {
                int x=left+(int)Math.round((1+pt.logFold()/xrange)*0.5*width);
                int y=pt.p()==0?top:bottom-(int)Math.round(-Math.log10(pt.p())/ymax*height);
                g.setColor(pt.p()<0.05 ? new Color(14,98,126,145) : new Color(122,126,128,125));
                if(pt.p()==0) g.fillPolygon(new int[]{x-4,x,x+4},new int[]{y+4,y-3,y+4},3);
                else g.fillOval(x-3,y-3,6,6);
            }
            g.setColor(Color.DARK_GRAY);g.drawLine(left,top,left,bottom);g.drawLine(left,bottom,left+width,bottom);
            g.drawString("log2(fold change)",left+width/2-55,bottom+53);
            g.rotate(-Math.PI/2);g.drawString("−log10(raw p)",-top-height/2-40,28);g.rotate(Math.PI/2);
            g.drawString("Blue points: raw p < 0.05.  Horizontal line: p = 0.05.  Triangles at the top denote p = 0.",left,bottom+94);
        } finally { g.dispose(); }
        if (!ImageIO.write(image,"PNG",output.toFile())) throw new IOException("PNG writer unavailable.");
    }
}
