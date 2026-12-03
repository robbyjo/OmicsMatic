/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cytometry.CytometryGates;
import org.jlinalg.cytometry.FcsReader;
import org.w3c.dom.Element;

/** Replay a selected hierarchy of raw linear scatter gates from a saved experiment. */
final class DivaScatter {
    private DivaScatter() {}
    record Step(int x,int y,CytometryGates.Region region) {}

    static Map<String,Long> run(DivaExperiment.Tube t,Path fcs,String leaf,String order,Path output,List<String> warnings) throws IOException {
        var chain=new ArrayList<DivaExperiment.Gate>();
        var g=t.gates().get(leaf);
        if (g==null || g.parent().isEmpty()) throw new IOException("Select a named scatter population below All Events");
        while (!g.parent().isEmpty()) { chain.add(g); g=t.gates().get(g.parent()); }
        Collections.reverse(chain);
        try (var reader=FcsReader.open(fcs,FcsReader.Limits.defaults(),StandardCharsets.ISO_8859_1,
                    FcsReader.TextPolicy.FACSDIVA_EXPORT,FcsReader.NumericPolicy.ALLOW_ASCII_SPACE_PADDING);
             var out=Files.newBufferedWriter(output)) {
            long total=reader.info().events();
            if (total!=g.count()) throw new IOException("FCS event count differs from the saved tube total");
            String name=reader.keyword("TUBE NAME");
            if (name!=null && !name.equals(t.name())) throw new IOException("FCS TUBE NAME disagrees with the selected tube");
            warnings.addAll(reader.info().warnings());
            var steps=new ArrayList<Step>();
            for (var gate:chain) steps.add(compile(gate,reader,order));
            long[] counts=new long[steps.size()];
            double[] event=new double[reader.info().parameters().size()];
            double[] xy=new double[2];
            out.write("population\tevent_index\n");
            long index=0;
            while (reader.readEvent(event)) {
                index++;
                for (int i=0;i<steps.size();i++) {
                    var step=steps.get(i);
                    xy[0]=event[step.x]; xy[1]=event[step.y];
                    if (!step.region.contains(xy)) break;
                    out.write(chain.get(i).path()+"\t"+index+"\n"); counts[i]++;
                }
            }
            if (index!=total) throw new IOException("Incomplete FCS event stream");
            var result=new LinkedHashMap<String,Long>();
            result.put(g.path(),total);
            for (int i=0;i<chain.size();i++) result.put(chain.get(i).path(),counts[i]);
            return result;
        }
    }
    private static Step compile(DivaExperiment.Gate gate,FcsReader reader,String order) throws IOException {
        if (!gate.type().equals("Region_Classifier")) throw new IOException("Scatter requires region classifiers in the selected ancestry");
        Element def=gate.definition(),r=DivaExperiment.only(def,"region");
        int x=channel(reader,r,def,"x",order),y=channel(reader,r,def,"y",order);
        var points=DivaExperiment.children(DivaExperiment.only(r,"points"),"point");
        double[][] vertices=new double[points.size()][2];
        for (int i=0;i<points.size();i++) for (int dim=0;dim<2;dim++) {
            double v=Double.parseDouble(points.get(i).getAttribute(dim==0?"x":"y"));
            if (!Double.isFinite(v)) throw new IOException("Nonfinite scatter gate coordinate");
            vertices[i][dim]=v;
        }
        String kind=r.getAttribute("type");
        if (!Set.of("POLYGON_REGION","RECTANGLE_REGION").contains(kind)) throw new IOException("Use replay for unsupported scatter region "+kind);
        if (kind.equals("RECTANGLE_REGION")) {
            var xx=new HashSet<Double>(); var yy=new HashSet<Double>(); var corners=new HashSet<List<Double>>();
            for (var v:vertices) { xx.add(v[0]); yy.add(v[1]); corners.add(List.of(v[0],v[1])); }
            if (xx.size()!=2 || yy.size()!=2 || corners.size()!=4) throw new IOException("Invalid rectangle vertices");
            double xMin=Collections.min(xx),xMax=Collections.max(xx),yMin=Collections.min(yy),yMax=Collections.max(yy);
            return new Step(x,y,p->p[0]>=xMin && p[0]<=xMax && p[1]>=yMin && p[1]<=yMax);
        }
        return new Step(x,y,CytometryGates.polygon(vertices));
    }
    private static int channel(FcsReader reader,Element region,Element gate,String axis,String order) throws IOException {
        String name=region.getAttribute(axis+"parm");
        if (!name.matches("(FSC|SSC)-[AHW]") ||
                !DivaExperiment.only(gate,"is_"+axis+"_parameter_scaled").getTextContent().equals("false") ||
                !DivaExperiment.only(gate,"is_"+axis+"_parameter_log").getTextContent().equals("false"))
            throw new IOException("Use replay for fluorescence, scaled or logarithmic gate coordinates");
        if (order.equals("swap-height-width")) {
            if (name.endsWith("-H")) name=name.substring(0,name.length()-1)+"W";
            else if (name.endsWith("-W")) name=name.substring(0,name.length()-1)+"H";
        }
        int index=-1;
        for (var p:reader.info().parameters()) if (p.name().equals(name)) {
            String[] amp=p.amplification().split(",",-1);
            if (index>=0 || amp.length!=2 || Double.parseDouble(amp[0])!=0 || Double.parseDouble(amp[1])!=0 ||
                    (p.gain()!=null && Double.parseDouble(p.gain())!=1))
                throw new IOException("Require a unique linear unit-gain FCS channel for "+name);
            index=p.index()-1;
        }
        if (index<0) throw new IOException("FCS channel is missing: "+name);
        return index;
    }
}
