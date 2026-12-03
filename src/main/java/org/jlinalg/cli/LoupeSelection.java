/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cytometry.CytometryGates;

final class LoupeSelection {
    static final String FORMAT="omicsmatic-visium-selection-v1";
    record Spot(String barcode,int row,int col,double x,double y,double diameter,boolean initial) {}
    final List<Spot> spots=new ArrayList<>();
    final Map<String,Integer> indexes=new HashMap<>();
    final boolean[] tissue;
    final String[] regions;
    final String source;
    final LoupeAlignment layout;
    int flagDifferences;
    final LoupeAlignment.Fit fit;

    LoupeSelection(Path positions,LoupeAlignment layout,Path landmarks,double diameter,String inputIdentity) throws IOException {
        this.layout=layout;
        var rows=VisiumInputs.positions(positions); var grid=new HashSet<LoupeAlignment.Grid>();
        for (var p:rows.values()) {
            var key=new LoupeAlignment.Grid(p.row(),p.col());
            if (!grid.add(key)) throw new IOException("Repeated array coordinate "+key);
            if (layout!=null) {
                var m=layout.spots.get(key);
                if (m==null || Math.abs(m.get("imageX")-p.x())>1 || Math.abs(m.get("imageY")-p.y())>1)
                    throw new IOException("Position file and alignment disagree at "+key+". Supply matching files from the same capture area.");
                if (m.tissue()!=p.tissue()) flagDifferences++;
            }
        }
        if (layout!=null && grid.size()!=layout.spots.size()) throw new IOException("Incomplete barcode grid for the alignment");
        if (landmarks!=null && layout==null) throw new IOException("An original alignment is required to fit fiducial landmarks");
        fit=landmarks==null?null:layout.register(landmarks);
        for (var entry:rows.entrySet()) {
            var p=entry.getValue(); String id=entry.getKey();
            if (id.chars().anyMatch(Character::isISOControl)) throw new IOException("Control character in barcode");
            var m=layout==null?null:layout.spots.get(new LoupeAlignment.Grid(p.row(),p.col()));
            var s=new Spot(id,p.row(),p.col(),m==null?p.x():m.get("imageX"),m==null?p.y():m.get("imageY"),
                    m==null?diameter:m.get("dia"),m==null?p.tissue():m.tissue());
            indexes.put(id,spots.size()); spots.add(s);
        }
        tissue=new boolean[spots.size()]; regions=new String[spots.size()]; Arrays.fill(regions,"");
        for (int i=0;i<spots.size();i++) tissue[i]=spots.get(i).initial();
        source=NextflowFiles.sha((FORMAT+"\n"+inputIdentity).getBytes(StandardCharsets.UTF_8));
    }

    int apply(Path edits) throws IOException {
        var obj=LoupeAlignment.object(LoupeAlignment.json(edits));
        if (!FORMAT.equals(obj.get("format")) || !source.equals(obj.get("source")))
            throw new IOException("Selection belongs to different inputs or landmark coordinates. Open the editor for this slide.");
        var actions=LoupeAlignment.array(obj.get("actions"));
        for (Object action:actions) {
            var a=LoupeAlignment.object(action);
            if (!(a.get("op") instanceof String op) || !Set.of("include","exclude","region","clear-region").contains(op))
                throw new IOException("Unknown spot-selection operation");
            String label="";
            if (op.equals("region")) {
                if (!(a.get("label") instanceof String s) || s.isBlank() || s.chars().anyMatch(Character::isISOControl))
                    throw new IOException("A region needs a nonempty single-line label");
                label=s;
            }
            BitSet hit=new BitSet(spots.size());
            if ("spots".equals(a.get("kind"))) {
                for (Object id:LoupeAlignment.array(a.get("barcodes"))) {
                    Integer i=indexes.get(id); if(i==null) throw new IOException("Unknown selection barcode: "+id); hit.set(i);
                }
            } else {
                var shape=shape(a);
                for (int i=0;i<spots.size();i++) {
                    Spot s=spots.get(i); if(shape.contains(new double[]{s.x(),s.y()})) hit.set(i);
                }
            }
            for (int i=hit.nextSetBit(0);i>=0;i=hit.nextSetBit(i+1)) {
                switch(op) {
                    case "include" -> tissue[i]=true;
                    case "exclude" -> {tissue[i]=false;regions[i]="";}
                    case "region" -> {if(tissue[i]) regions[i]=label;}
                    case "clear-region" -> regions[i]="";
                    default -> throw new AssertionError(op);
                }
            }
        }
        return actions.size();
    }
    private static CytometryGates.Region shape(Map<String,Object> a) throws IOException {
        if ("circle".equals(a.get("kind"))) {
            double[] c=point(a.get("center")); double r=LoupeAlignment.number(a.get("radius"),"circle radius");
            if (!(r>0)) throw new IOException("Circle radius must be positive");
            return p->Math.hypot(p[0]-c[0],p[1]-c[1])<=r;
        }
        if (!"polygon".equals(a.get("kind"))) throw new IOException("Expected spots, polygon or circle selection");
        var points=LoupeAlignment.array(a.get("points"));double[][] xy=new double[points.size()][];
        for (int i=0;i<xy.length;i++) xy[i]=point(points.get(i));
        return CytometryGates.polygon(xy);
    }
    private static double[] point(Object v) throws IOException {
        var xy=LoupeAlignment.array(v);if(xy.size()!=2) throw new IOException("A selection vertex needs x and y");
        return new double[]{LoupeAlignment.number(xy.get(0),"x"),LoupeAlignment.number(xy.get(1),"y")};
    }

    int write(Path dir) throws IOException {
        int selected=0;
        try(var positions=Files.newBufferedWriter(dir.resolve("tissue_positions.csv"));
            var barcodes=Files.newBufferedWriter(dir.resolve("tissue-barcodes.tsv"));
            var roi=Files.newBufferedWriter(dir.resolve("barcode-regions.csv"))) {
            positions.write("barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n");
            roi.write("Barcode,Region\n");
            for(int i=0;i<spots.size();i++) {
                var s=spots.get(i);
                positions.write(csv(s.barcode())+","+(tissue[i]?1:0)+","+s.row()+","+s.col()+","+s.y()+","+s.x()+"\n");
                if(tissue[i]) { selected++;barcodes.write(s.barcode()+"\n"); }
                if(!regions[i].isEmpty()) roi.write(csv(s.barcode())+","+csv(regions[i])+"\n");
                if(layout!=null && tissue[i]!=s.initial()) {
                    var m=layout.spots.get(new LoupeAlignment.Grid(s.row(),s.col())).values();
                    if(tissue[i]) m.put("tissue",true); else m.remove("tissue");
                }
            }
        }
        if(layout!=null) Files.writeString(dir.resolve("alignment.json"),NextflowJson.parameters(layout.root)+"\n");
        return selected;
    }
    private static String csv(String value) {
        return value.indexOf(',')<0 && value.indexOf('"')<0 ? value : "\""+value.replace("\"","\"\"")+"\"";
    }
}
