/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;

/** Labeled square matrices and unphased diploid genotype tables. Values are stored only above the diagonal. */
final class LdHeatmapData {
    record Marker(String id, long position, int inputColumn) {}
    final List<Marker> markers;
    final double[][] values;
    final int[][] complete;
    final boolean assumedMap;
    final int inputMarkers;
    final int samples;

    private LdHeatmapData(List<Marker> markers, boolean assumedMap, int inputMarkers, int samples) throws IOException {
        this.markers = List.copyOf(markers);
        this.assumedMap = assumedMap;
        this.inputMarkers = inputMarkers;
        this.samples = samples;
        int n = markers.size();
        long pairs = (long)n * (n-1) / 2;
        if (pairs > Runtime.getRuntime().maxMemory() / (samples == 0 ? 16 : 24))
            throw new IOException("The LD triangle exceeds the available Java heap. Select a smaller region or increase -Xmx");
        values = new double[n][];
        complete = samples == 0 ? null : new int[n][];
        for (int i = 0; i < n; i++) {
            values[i] = new double[n-i-1];
            if (complete != null) complete[i] = new int[n-i-1];
        }
    }
    private static CSVParser open(Path path) throws IOException {
        String name = path.getFileName().toString().toLowerCase(Locale.ROOT).replaceFirst("\\.gz$","");
        return (name.endsWith(".csv") ? CSVFormat.DEFAULT : CSVFormat.TDF).parse(FollowupSupport.textReader(path));
    }
    private static boolean missing(String s) {
        return s.isEmpty() || s.equals("NA") || s.equals(".") || s.equals("NaN");
    }
    private static void checkId(String s) throws IOException {
        if (s.isBlank() || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonempty, single-line marker and sample identifiers");
    }
    private static List<Marker> markers(List<String> ids, Path positions) throws IOException {
        var res = new ArrayList<Marker>(ids.size());
        if (positions == null) {
            for (int i=0; i<ids.size(); i++) res.add(new Marker(ids.get(i),1000L*(i+1),i));
            return res;
        }
        try (var in = open(positions)) {
            var rows = in.iterator();
            if (!rows.hasNext() || !rows.next().toList().equals(List.of("marker","position")))
                throw new IOException("The position file must start with marker and position columns");
            for (int i=0; i<ids.size(); i++) {
                if (!rows.hasNext()) throw new IOException("Missing position for " + ids.get(i));
                var row = rows.next();
                if (row.size()!=2 || !row.get(0).equals(ids.get(i))) throw new IOException("Position marker does not match input order at " + ids.get(i));
                long bp = Long.parseLong(row.get(1).strip());
                if (bp < 0 || bp > (1L<<53)) throw new IOException("Supply nonnegative physical positions within the exact numeric range");
                res.add(new Marker(ids.get(i),bp,i));
            }
            if (rows.hasNext()) throw new IOException("Unexpected additional positions");
        }
        return res;
    }
    static LdHeatmapData read(Path path, Path pos, boolean genotypes, String measure, List<String> warnings) throws IOException {
        try (var in = open(path)) {
            var rows = in.iterator();
            if (!rows.hasNext()) throw new VariantScoreAnalysis.Unavailable("Empty input table");
            List<String> header = rows.next().toList();
            if (header.size()<3) throw new IOException("Supply at least two markers and an identifier column");
            if (genotypes && !header.get(0).equals("sample")) throw new IOException("Start the genotype header with sample");
            var ids = header.subList(1,header.size());
            var names = new HashSet<String>();
            for (String id : ids) {
                checkId(id);
                if (!names.add(id)) throw new IOException("Duplicate marker " + id);
            }
            List<Marker> loci = markers(ids,pos);
            if (pos == null) warnings.add("Positions were not supplied. The map uses assumed 1 kb spacing. Supply --positions for a physical map.");
            if (genotypes) return fromGenotypes(loci,rows,pos==null,measure,warnings);
            var data = new LdHeatmapData(loci,pos==null,loci.size(),0);
            int blank = 0, outside = 0;
            for (int i=0; i<loci.size(); i++) {
                if (!rows.hasNext()) throw new IOException("Matrix must be square. Missing row " + ids.get(i));
                var row=rows.next();
                if (row.size()!=header.size() || !row.get(0).equals(ids.get(i)))
                    throw new IOException("Square matrix labels and widths must match the header in source order at row " + (i+1));
                for (int j=0; j<loci.size(); j++) {
                    String s=row.get(j+1).strip();
                    double ld = missing(s) ? Double.NaN : switch (s) {
                        case "Inf","+Inf" -> Double.POSITIVE_INFINITY;
                        case "-Inf" -> Double.NEGATIVE_INFINITY;
                        default -> Double.parseDouble(s);
                    };
                    if (j<=i) continue;
                    data.values[i][j-i-1] = ld;
                    if (Double.isNaN(ld)) blank++;
                    else if (ld<0 || ld>1) outside++;
                }
            }
            if (rows.hasNext()) throw new IOException("More matrix rows than column labels");
            if (blank>0) warnings.add(blank + " upper-triangle measurements are missing. Their cells are transparent.");
            if (outside>0) warnings.add(outside + " supplied measurements are outside [0,1]. Their values are retained and their cells are transparent. Verify the LD measure.");
            return data;
        }
    }
    private static LdHeatmapData fromGenotypes(List<Marker> loci, Iterator<CSVRecord> rows, boolean assumed,
                                                String measure, List<String> warnings) throws IOException {
        int n=loci.size();
        var calls = new ArrayList<byte[]>();
        var samples = new HashSet<String>();
        long[] typed = new long[n], alleleCount=new long[n];
        while (rows.hasNext()) {
            var row=rows.next();
            if (row.size()!=n+1) throw new IOException("Genotype row width does not match header at record " + row.getRecordNumber());
            checkId(row.get(0));
            if (!samples.add(row.get(0))) throw new IOException("Duplicate sample identifier at record " + row.getRecordNumber());
            byte[] call=new byte[n];
            for (int j=0; j<n; j++) {
                String s=row.get(j+1).strip();
                if (missing(s)) { call[j]=-1; continue; }
                if (s.length()!=1 || s.charAt(0)<'0' || s.charAt(0)>'2') throw new IOException("Supply hard calls 0, 1, 2 or NA at record " + row.getRecordNumber() + ", " + loci.get(j).id());
                call[j]=(byte)(s.charAt(0)-'0');
                alleleCount[j]+=call[j]; typed[j]++;
            }
            calls.add(call);
        }
        var retained=new ArrayList<Marker>();
        var dropped=new ArrayList<String>();
        for (Marker m:loci) {
            int j=m.inputColumn();
            if (alleleCount[j]>0 && alleleCount[j]<2*typed[j]) retained.add(m);
            else dropped.add(m.id());
        }
        if (!dropped.isEmpty()) warnings.add("Excluded markers with fewer than two observed alleles: " + String.join(", ",dropped));
        if (retained.size()<2) throw new VariantScoreAnalysis.Unavailable("Fewer than two markers have two observed alleles. Check genotype calls");
        retained.sort(Comparator.comparingLong(Marker::position));
        var data=new LdHeatmapData(retained,assumed,n,calls.size());
        int empty=0;
        for (int i=0; i<retained.size(); i++) {
            int a=retained.get(i).inputColumn();
            for (int j=i+1; j<retained.size(); j++) {
                int b=retained.get(j).inputColumn();
                var pair=LdHeatmapLikelihood.estimate(calls,a,b,alleleCount,typed,measure);
                data.values[i][j-i-1]=pair.ld();
                data.complete[i][j-i-1]=pair.complete();
                if (pair.complete()==0) empty++;
            }
        }
        if (empty>0) warnings.add(empty+" marker pairs have no jointly typed individuals. The source optimizer returns a value on a flat likelihood; exclude these pairs from interpretation using n_complete.");
        return data;
    }
    private static String number(double v) {
        if (Double.isNaN(v)) return "NA";
        if (Double.isInfinite(v)) return v>0 ? "Inf" : "-Inf";
        return Double.toString(v);
    }
    void write(Path dir,String[] palette) throws IOException {
        try (var out=Files.newBufferedWriter(dir.resolve("ld.tsv"));
             var pairs=VariantScoreAnalysis.output(dir,"pairs.tsv","marker_i","marker_j","ld","palette_index","color","n_complete");
             var positions=VariantScoreAnalysis.output(dir,"markers.tsv","marker","position","source_column")) {
            String[] row=new String[markers.size()+1];
            row[0]="marker";
            for (int j=0;j<markers.size();j++) row[j+1]=markers.get(j).id();
            FollowupSupport.row(out,row);
            for (int i=0;i<markers.size();i++) {
                Marker m=markers.get(i);
                positions.printRecord(m.id(),m.position(),m.inputColumn()+1);
                row[0]=m.id();
                Arrays.fill(row,1,i+2,"NA");
                for (int j=i+1;j<markers.size();j++) {
                    int k=j-i-1;
                    double v=values[i][k];
                    String s=number(v);
                    int bin=LdHeatmapSvg.bin(v,palette.length);
                    row[j+1]=s;
                    pairs.printRecord(m.id(),markers.get(j).id(),s,bin<0 ? "NA" : bin+1,
                                      bin<0 ? "NA" : palette[bin],complete==null ? "NA" : complete[i][k]);
                }
                FollowupSupport.row(out,row);
            }
        }
    }
}
