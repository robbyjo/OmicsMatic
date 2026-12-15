/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Marker-keyed cutoffs for GenomeStudio, with an ordered view for the GTC caller. */
final class ZcallCutoffs {
    record Pair(double tx,double ty) {
        boolean available() {return Double.isFinite(tx) && Double.isFinite(ty);}
    }
    final Map<String,Pair> byMarker=new LinkedHashMap<>();
    final java.util.ArrayList<String> order=new java.util.ArrayList<>();
    final java.util.ArrayList<Pair> inOrder=new java.util.ArrayList<>();
    private ZcallCutoffs() {}

    static ZcallCutoffs load(Path file,List<String> warnings) throws IOException {
        var result=new ZcallCutoffs();
        int duplicate=0;
        try (var reader=GwasE2gTsv.open(file)) {
            String first=reader.readLine();
            if (first==null) throw new IOException("Empty zCall threshold table: "+file);
            String[] h=first.replaceFirst("^\uFEFF","").split("\t",-1);
            if (h.length<3 || !(h[0].equalsIgnoreCase("SNP") || h[0].equalsIgnoreCase("marker"))
                    || !h[1].equalsIgnoreCase("Tx") || !h[2].equalsIgnoreCase("Ty"))
                throw new IOException("Threshold table must begin with tab-separated SNP, Tx, Ty columns");
            String line;int n=1;
            while ((line=reader.readLine())!=null) {
                n++;String[] f=line.split("\t",-1);
                if (f.length!=h.length) throw new IOException("Wrong threshold column count at "+file+":"+n);
                String id=ZcallReport.plinkId(f[0],"threshold marker");
                Pair v=new Pair(number(f[1],id),number(f[2],id));
                result.order.add(id);result.inOrder.add(v);
                if (result.byMarker.put(id,v)!=null) duplicate++;
            }
        }
        if (duplicate>0) warnings.add(duplicate+" repeated marker thresholds. GenomeStudio uses the last row for a repeated ID; check probe identities.");
        return result;
    }
    Pair get(String marker) throws IOException {
        Pair val=byMarker.get(marker);
        if (val==null) throw new IOException("No threshold row for marker "+marker+". Align the table to the assay; enter NA for an unavailable cutoff");
        return val;
    }
    private static double number(String text,String marker) throws IOException {
        if (text.equalsIgnoreCase("NA") || text.equalsIgnoreCase("NaN")) return Double.NaN;
        try {
            double v=Double.parseDouble(text);
            if (Double.isFinite(v)) return v;
        } catch (NumberFormatException ignored) { /* Retain the marker in the error message. */ }
        throw new IOException("Invalid zCall threshold "+text+" at "+marker);
    }
}
