/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import javax.xml.stream.*;

final class ReViewerPileup {
    private static final String SVG = "http://www.w3.org/2000/svg";
    private static final int BASE = 10;
    private static final Pattern LEFT = Pattern.compile("M 10 (\\d+) h (\\d+) v 18 h -\\d+ .+");
    private static final Pattern LABEL = Pattern.compile("(\\d+) units");
    private ReViewerPileup() {}

    private static final class Band {
        final int left,right,labelY,bases;
        final StringBuilder sequence = new StringBuilder();
        int copies,rects,unitWidth;
        String color;
        int[][] counts;
        Band(int x1,int x2,int y) throws IOException {
            if (x1<10 || x1%BASE!=0 || x2<=x1 || x2%BASE!=0)
                throw new IOException("Repeat label outside the original 10-pixel base grid");
            left=x1;right=x2;labelY=y;bases=(x2-x1)/BASE;
        }
        int pos(int x) { return (x-left)/BASE; }
        void referenceRect(int x,int width,String fill) throws IOException {
            if (x!=left+(long)rects*unitWidth || width<=0 || width%BASE!=0 || (rects>0 && (width!=unitWidth || !fill.equals(color))))
                throw new IOException("Inconsistent repeat-unit rectangles");
            unitWidth=width;color=fill;rects++;
        }
        String motif() throws IOException {
            if (rects!=copies || copies<1 || (long)unitWidth*copies!=right-left || sequence.length()!=bases)
                throw new IOException("Reference bases, copy count and rendered rectangles disagree");
            String motif=sequence.substring(0,unitWidth/BASE);
            for (int i=0;i<bases;i++) if (sequence.charAt(i)!=motif.charAt(i%motif.length()))
                throw new IOException("Inconsistent reference motif in rendered repeat band");
            return motif;
        }
        int[][] counts() throws IOException {
            if (counts==null) {
                // Require one reference glyph per base before allocating from file dimensions.
                motif();
                counts=new int[8][bases];
            }
            return counts;
        }
    }
    private record Hap(int y,List<Band> bands) {}
    private record Gray(int x,int end,int textY) {}

    static void run(Map<String,String> opt,Path work,Map<String,Object> meta,List<String> warnings) throws Exception {
        Path input=ExpansionHunterCli.input(opt,"svg",meta);
        var factory=XMLInputFactory.newFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES,false);
        factory.setXMLResolver((id,url,base,ns)->{throw new XMLStreamException("External XML resources are disabled");});
        List<Hap> haplotypes;
        try (var reader=FollowupSupport.textReader(input)) {
            var xml=factory.createXMLStreamReader(reader);
            try { haplotypes=read(xml); } finally {xml.close();}
        }
        int visible=0,empty=0;
        try (var alleles=VariantScoreAnalysis.output(work,"alleles.tsv","haplotype","repeat_index","motif","copies","repeat_bp","matched_bases","matched_depth","unique_match_bases","ambiguous_match_bases","gray_bases");
             var sites=VariantScoreAnalysis.output(work,"positions.tsv","haplotype","repeat_index","repeat_offset0","display_offset0","reference","unique_matches","ambiguous_matches","gray_bases","gray_A","gray_C","gray_G","gray_T","gray_other");
             var panels=VariantScoreAnalysis.output(work,"haplotypes.tsv","haplotype","visible_repeats")) {
            for (int h=0;h<haplotypes.size();h++) {
                var bands=haplotypes.get(h).bands; panels.printRecord(h+1,bands.size());
                if (bands.isEmpty()) empty++;
                for (int b=0;b<bands.size();b++) {
                    Band band=bands.get(b);String motif=band.motif();int[][] c=band.counts();
                    long unique=0,ambiguous=0,gray=0;
                    for (int i=0;i<band.bases;i++) {
                        unique+=c[0][i];ambiguous+=c[1][i];gray+=c[2][i];
                        sites.printRecord(h+1,b+1,i,(band.left-10)/BASE+i,band.sequence.charAt(i),c[0][i],c[1][i],c[2][i],
                                c[3][i],c[4][i],c[5][i],c[6][i],c[7][i]);
                    }
                    long matches=unique+ambiguous;
                    alleles.printRecord(h+1,b+1,motif,band.copies,band.bases,matches,matches/(double)band.bases,unique,ambiguous,gray);
                    visible++;
                }
            }
        }
        meta.put("haplotypes",haplotypes.size()); meta.put("visible_repeat_bands",visible);
        meta.put("scope","Displayed haplotype coordinates in an original-resolution REViewer pileup");
        if (empty>0) warnings.add(empty+" haplotype panels have no displayed repeat band. Check original metrics for zero-copy alleles.");
    }

    private static List<Hap> read(XMLStreamReader xml) throws XMLStreamException,IOException {
        var parser=new Parser();
        int depth=0;
        while (xml.hasNext()) {
            int ev=xml.next();
            if (ev==XMLStreamConstants.DTD) throw new IOException("DTD is not supported in a pileup SVG");
            if (ev==XMLStreamConstants.END_ELEMENT) {depth--;continue;}
            if (ev!=XMLStreamConstants.START_ELEMENT) continue;
            depth++;
            if (depth==1 && !(xml.getLocalName().equals("svg") && SVG.equals(xml.getNamespaceURI())))
                throw new IOException("Expected an original REViewer SVG");
            if (depth!=2 || !SVG.equals(xml.getNamespaceURI())) continue;
            if (xml.getAttributeValue(null,"transform")!=null)
                throw new IOException("Use the untransformed original REViewer SVG");
            switch (xml.getLocalName()) {
                case "line" -> {
                    if ("url(#arrow)".equals(attr(xml,"marker-end")))
                        parser.arrow(num(xml,"x1"),num(xml,"x2"),num(xml,"y1"));
                }
                case "path" -> {
                    if ("url(#BlueWhiteBlue)".equals(attr(xml,"fill"))) parser.flank(attr(xml,"d"));
                }
                case "rect" -> parser.rectangle(xml);
                case "text" -> {
                    int x=num(xml,"x"),y=num(xml,"y");
                    parser.text(x,y,xml.getElementText());depth--;
                }
                default -> { /* The gradient definitions carry no read evidence. */ }
            }
        }
        if (parser.haps.isEmpty() || !parser.pending.isEmpty())
            throw new IOException("Missing native haplotype geometry. Supply an original REViewer v0.2.7 SVG");
        return parser.haps;
    }
    private static final class Parser {
        final List<Hap> haps=new ArrayList<>();
        List<Band> pending=new ArrayList<>();
        Hap current;
        Gray gray;
        void arrow(int left,int right,int y) throws IOException {
            Band band=new Band(left,right,y);
            if (!pending.isEmpty()) {
                Band prior=pending.get(pending.size()-1);
                if (prior.right>left || prior.labelY!=y) throw new IOException("Overlapping or displaced repeat labels");
            }
            pending.add(band);gray=null;
        }
        void flank(String path) throws IOException {
            var left=LEFT.matcher(path);
            if (left.matches()) {
                int y=Integer.parseInt(left.group(1));
                if (current!=null && y<=current.y) throw new IOException("Haplotype bands out of order");
                for (Band band:pending) if (y!=band.labelY+11 || band.copies<1) throw new IOException("Unresolved repeat label");
                current=new Hap(y,pending);haps.add(current);pending=new ArrayList<>();
            }
            gray=null;
        }
        Band inside(int x) {
            for (Band band:current.bands) if (x>=band.left && x<band.right) return band;
            return null;
        }
        void rectangle(XMLStreamReader xml) throws IOException {
            if (current==null) throw new IOException("Missing haplotype path before rectangle");
            int x=num(xml,"x"),y=num(xml,"y"),width=num(xml,"width"),height=num(xml,"height");
            if (width<0 || width%BASE!=0 || x%BASE!=0) throw new IOException("Off-grid rectangle in original pileup");
            int end=Math.addExact(x,width);
            String fill=attr(xml,"fill");
            gray=null;
            if (y==current.y && height==18 && (fill.equals("url(#OrangeWhiteOrange)") || fill.equals("url(#GreenWhiteGreen)"))) {
                Band band=inside(x);
                if (band==null || end>band.right) throw new IOException("Reference rectangle outside its labeled repeat");
                band.referenceRect(x,width,fill);
            } else if (y>current.y && height==10) {
                boolean opaque=switch(attr(xml,"opacity")) {
                    case "1","1.0" -> true;
                    case "0.7" -> false;
                    default -> throw new IOException("Unrecognized read opacity");
                };
                if (fill.equals("#cdcdcd")) gray=new Gray(x,end,y+5);
                for (Band band:current.bands) {
                    int start=Math.max(x,band.left),stop=Math.min(end,band.right);
                    if (stop<=start) continue;
                    boolean matching=(fill.equals("#fc8d62") && "url(#OrangeWhiteOrange)".equals(band.color))
                            || (fill.equals("#66c2a5") && "url(#GreenWhiteGreen)".equals(band.color));
                    if (gray==null && !matching) continue;
                    int[] counts=band.counts()[gray!=null?2:(opaque?0:1)];
                    for (int i=band.pos(start);i<band.pos(stop);i++) counts[i]++;
                }
            }
        }
        void text(int x,int y,String value) throws IOException {
            if (!pending.isEmpty() && y==pending.get(pending.size()-1).labelY) {
                Band band=pending.get(pending.size()-1);
                var m=LABEL.matcher(value.strip());
                if (!m.matches() || x!=band.left+(band.right-band.left)/2) throw new IOException("Invalid repeat copy label");
                int copies=Integer.parseInt(m.group(1));
                if (copies<1 || (band.copies!=0 && copies!=band.copies)) throw new IOException("Inconsistent repeat copy labels");
                band.copies=copies;
            } else if (current!=null && value.length()==1 && x%BASE==5) {
                Band band=inside(x);
                if (band==null) return;
                int pos=band.pos(x);char c=value.charAt(0);
                if (y==current.y+9) {
                    if ("ACGTRYSWKMBDHVN".indexOf(c)<0 || pos!=band.sequence.length())
                        throw new IOException("Missing or out-of-order reference glyph");
                    band.sequence.append(c);
                } else if (gray!=null && y==gray.textY && x>=gray.x && x<gray.end) {
                    int k="ACGT".indexOf(c);band.counts()[k<0?7:3+k][pos]++;
                }
            }
        }
    }
    private static String attr(XMLStreamReader xml,String name) {
        String value=xml.getAttributeValue(null,name);return value==null?"":value;
    }
    private static int num(XMLStreamReader xml,String name) throws IOException {
        try {return Integer.parseInt(attr(xml,name));}
        catch (NumberFormatException ex) {throw new IOException("Expected integer "+name+" in original REViewer coordinates");}
    }
}
