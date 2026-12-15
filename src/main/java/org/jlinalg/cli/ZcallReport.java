/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;

/** The authors' marker-major GenomeStudio report, streamed one marker at a time. */
final class ZcallReport implements AutoCloseable {
    private final BufferedReader input;
    private final Path path;
    private final List<String> samples;
    private final String[] calls;
    private final double[] xs,ys;
    private String marker,chromosome,position;
    private long line=1;

    ZcallReport(Path path) throws IOException {
        this.path=path;
        input=GwasE2gTsv.open(path);
        try {
            String first=input.readLine();
            if (first==null) throw new IOException("Empty zCall GenomeStudio report: "+path);
            if (first.startsWith("\ufeff")) first=first.substring(1);
            String[] h=first.split("\t",-1);
            if (h.length<6 || (h.length-3)%3!=0 || !h[0].equals("Name") || !h[1].equals("Chr") || !h[2].equals("Position"))
                throw new IOException("Export a marker-major table headed Name, Chr, Position followed by sample.GType, sample.X, sample.Y triplets: "+path);
            var ids=new ArrayList<String>();var seen=new HashSet<String>();
            for (int i=3;i<h.length;i+=3) {
                if (!h[i].endsWith(".GType")) throw new IOException("Expected sample.GType at column "+(i+1)+" in "+path);
                String id=plinkId(h[i].substring(0,h[i].length()-6),"sample");
                if (!seen.add(id) || !h[i+1].equals(id+".X") || !h[i+2].equals(id+".Y"))
                    throw new IOException("Duplicate or mismatched genotype/X/Y triplet for sample "+id);
                ids.add(id);
            }
            samples=List.copyOf(ids);
            calls=new String[samples.size()]; xs=new double[calls.length];ys=new double[calls.length];
        } catch (IOException | RuntimeException e) { input.close();throw e; }
    }

    List<String> samples() {return samples;}
    String marker() {return marker;}
    String chromosome() {return chromosome;}
    String position() {return position;}
    String genotype(int i) {return calls[i];}
    double x(int i) {return xs[i];}
    double y(int i) {return ys[i];}

    boolean next() throws IOException {
        String raw=input.readLine();
        if (raw==null) return false;
        line++;
        String[] f=raw.split("\t",-1);
        if (f.length!=3+3*calls.length) throw new IOException(path+":"+line+" has "+f.length+" fields; expected "+(3+3*calls.length));
        marker=plinkId(f[0],"marker");chromosome=plinkId(f[1],"chromosome");position=f[2];
        try {
            if (Long.parseLong(position)<0) throw new NumberFormatException();
        } catch (NumberFormatException e) {throw new IOException("Expected a nonnegative base-pair position at "+marker+": "+position);}
        for (int i=0;i<calls.length;i++) {
            int j=3+3*i;
            calls[i]=switch (f[j]) {
                case "AA"->"AA";case "AB"->"AB";case "BA"->"BA";case "BB"->"BB";case "NC"->"NC";
                default ->throw new IOException("Expected AA/AB/BA/BB/NC, found '"+f[j]+"' for "+marker+" / "+samples.get(i));
            };
            xs[i]=intensity(f[j+1],i);ys[i]=intensity(f[j+2],i);
        }
        return true;
    }
    static String plinkId(String value,String kind) throws IOException {
        if (value.isEmpty() || value.chars().anyMatch(c->Character.isWhitespace(c) || Character.isISOControl(c)))
            throw new IOException("Supply a nonempty "+kind+" ID without whitespace for PLINK: "+value);
        return value;
    }
    private double intensity(String raw,int sample) throws IOException {
        if (raw.equalsIgnoreCase("NaN")) return Double.NaN;
        try {
            double v=Double.parseDouble(raw);
            if (Double.isFinite(v)) return v;
        } catch (NumberFormatException ignored) { /* Identify the marker/sample in the diagnostic. */ }
        throw new IOException("Invalid normalized intensity '"+raw+"' for "+marker+" / "+samples.get(sample)+". Use NaN for missing intensities.");
    }
    @Override public void close() throws IOException {input.close();}
}
