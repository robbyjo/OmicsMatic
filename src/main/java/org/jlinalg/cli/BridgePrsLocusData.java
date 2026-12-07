/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.jlinalg.genetics.PlinkBedDataset;

/** A named locus in effect-allele dosage units for the 2023 BridgePRS functions.R. */
final class BridgePrsLocusData {
    private BridgePrsLocusData() {}
    record Variant(String id, String effect, String reference, double beta, double af) {}
    record Locus(List<Variant> variants, RealMatrix covariance) {}
    record SampleKey(String fid, String iid) {}

    static Path file(Path p) throws IOException {
        if (!Files.exists(p)) throw new NoSuchFileException(p.toString());
        if (!Files.isRegularFile(p)) throw new IOException("Expected a regular file: " + p);
        return p;
    }
    static double numeric(String s) throws IOException {
        try {
            double d = Double.parseDouble(s);
            if (Double.isFinite(d)) return d;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite number: " + s);
    }
    static String[] fields(String s) { return s.strip().split("\\s+"); }

    static List<Variant> variants(Path path, String betaName, boolean needAf) throws IOException {
        try (var reader = FollowupSupport.textReader(file(path))) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty variant table: " + path);
            List<String> columns = List.of(fields(header));
            var required = new ArrayList<>(List.of("snp", "effect.allele", "ref.allele", betaName));
            if (needAf) required.add("af");
            if (!columns.containsAll(required) || new HashSet<>(columns).size() != columns.size())
                throw new IOException("Require distinct variant columns including " + required);
            List<Variant> result = new ArrayList<>();
            var seen = new HashSet<String>();
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = fields(line);
                if (row.length != columns.size()) throw new IOException("Invalid variant row in " + path);
                String id = row[columns.indexOf("snp")], a = row[columns.indexOf("effect.allele")],
                        other = row[columns.indexOf("ref.allele")];
                if (!seen.add(id) || a.equals(other)) throw new IOException("Duplicate SNP or unresolved alleles: " + id);
                double af = needAf ? numeric(row[columns.indexOf("af")]) : Double.NaN;
                if (needAf && (af < 0 || af > 1)) throw new IOException("Invalid allele frequency for " + id);
                result.add(new Variant(id, a, other, numeric(row[columns.indexOf(betaName)]), af));
            }
            if (result.isEmpty()) throw new IOException("No variants in " + path);
            return result;
        }
    }

    static RealMatrix matrix(Path path, List<Variant> variants) throws IOException {
        try (var reader = FollowupSupport.textReader(file(path))) {
            String header = reader.readLine();
            List<String> columns = header == null ? List.of() : List.of(fields(header));
            int n = variants.size();
            if (columns.size() != n+1 || !columns.get(0).equals("snp") || new HashSet<>(columns).size() != n+1)
                throw new IOException("Matrix must start with snp and one column per distinct variant");
            int[] order = new int[n];
            Map<String,Integer> ids = new HashMap<>();
            for (int i = 0; i < n; i++) {
                String id = variants.get(i).id();
                order[i] = columns.indexOf(id);
                if (order[i] < 1) throw new IOException("Required matrix column missing: " + id);
                ids.put(id, i);
            }
            boolean[] seen = new boolean[n];
            double[][] values = new double[n][n];
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = fields(line);
                Integer i = ids.get(row[0]);
                if (row.length != n+1 || i == null || seen[i]) throw new IOException("Invalid matrix row: " + row[0]);
                seen[i] = true;
                for (int j = 0; j < n; j++) values[i][j] = numeric(row[order[j]]);
            }
            for (int i = 0; i < n; i++) {
                if (!seen[i]) throw new IOException("Missing matrix row " + variants.get(i).id());
                for (int j = 0; j < i; j++)
                    if (Math.abs(values[i][j]-values[j][i]) > 1e-12 * Math.max(1, Math.max(Math.abs(values[i][j]), Math.abs(values[j][i]))))
                        throw new IOException("Input matrix is asymmetric at " + variants.get(i).id() + " and " + variants.get(j).id());
            }
            return new Array2DRowRealMatrix(values, false);
        }
    }

    private static String complement(String a) {
        return switch(a) { case "A" -> "T"; case "T" -> "A"; case "C" -> "G"; case "G" -> "C"; default -> ""; };
    }
    static int orientation(String a, String b, String effect, String other, boolean strand) {
        if (a.equals(effect) && b.equals(other)) return 1;
        if (b.equals(effect) && a.equals(other)) return -1;
        return strand ? orientation(complement(a),complement(b),effect,other,false) : 0;
    }

    private static int[] sampleRows(List<PlinkBedDataset.Sample> samples, Path keep) throws IOException {
        if (keep == null) return java.util.stream.IntStream.range(0, samples.size()).toArray();
        var ids = new HashSet<SampleKey>();
        try (BufferedReader r = FollowupSupport.textReader(file(keep))) {
            for (String line; (line=r.readLine())!=null;) {
                String[] f=fields(line);
                if (f.length!=2) throw new IOException("LD sample file requires FID IID pairs");
                if (ids.isEmpty() && (f[0].equals("#FID") || f[0].equals("FID")) && f[1].equals("IID")) continue;
                if (!ids.add(new SampleKey(f[0],f[1]))) throw new IOException("Duplicate LD sample: " + line);
            }
        }
        int[] selected = java.util.stream.IntStream.range(0,samples.size()).filter(i ->
                ids.contains(new SampleKey(samples.get(i).familyId(), samples.get(i).individualId()))).toArray();
        if (selected.length != ids.size()) throw new IOException("LD sample file includes unknown FID/IID pairs");
        return selected;
    }

    static Locus load(Map<String,String> opts, Map<String,String> digests, List<String> warnings,
                      Map<String,Variant> prior) throws IOException {
        boolean useBed=opts.containsKey("bfile");
        if (useBed == opts.containsKey("ld")) throw new IOException("Supply exactly one of --bfile and --ld");
        if (!useBed && opts.containsKey("keep")) throw new IOException("--keep applies to BED reference samples");
        Path input=file(Path.of(FollowupSupport.required(opts,"variants")));
        List<Variant> rows=variants(input,"beta",!useBed);
        digests.put(input.toString(),FollowupSupport.hash(input));
        if (!useBed) {
            Path ld=file(Path.of(opts.get("ld"))); digests.put(ld.toString(),FollowupSupport.hash(ld));
            return new Locus(rows,matrix(ld,rows));
        }
        Path bed=Path.of(opts.get("bfile"));
        for (String ext:List.of(".bed",".bim",".fam")) {
            Path p=file(Path.of(bed+ext)); digests.put(p.toString(),FollowupSupport.hash(p));
        }
        Path keep=opts.containsKey("keep")?file(Path.of(opts.get("keep"))):null;
        if (keep!=null) digests.put(keep.toString(),FollowupSupport.hash(keep));
        var byId=new LinkedHashMap<String,Variant>();
        for (Variant v:rows) byId.put(v.id(),v);
        boolean strand=FollowupSupport.bool(opts,"strand-check",false);
        if (prior != null) {
            rows = rows.stream().filter(v -> prior.containsKey(v.id())).map(v -> {
                Variant p = prior.get(v.id());
                int orientation = orientation(v.effect(),v.reference(),p.effect(),p.reference(),strand);
                if (orientation==0) warnings.add("Unmatched target summary alleles for "+v.id()+"; its score contribution is zero as in BridgePRS.");
                return new Variant(v.id(), p.effect(), p.reference(), v.beta()*orientation, Double.NaN);
            }).toList();
            if (rows.isEmpty()) throw new IOException("No overlapping prior and target SNPs");
            byId.clear();
            Map<String,Variant> overlap = new HashMap<>();
            for (Variant row : rows) overlap.put(row.id(),row);
            try (var bim = Files.newBufferedReader(Path.of(bed+".bim"))) {
                for (String line; (line=bim.readLine())!=null;) {
                    String[] f=fields(line);
                    if (f.length!=6) throw new IOException("Invalid BIM row");
                    Variant v=overlap.get(f[1]);
                    if (v!=null) byId.put(v.id(),v);
                }
            }
            if (byId.isEmpty()) throw new IOException("No shared SNPs in the target reference BIM");
            if (byId.size()!=overlap.size()) warnings.add((overlap.size()-byId.size())+" shared summary SNPs were absent from the target BIM.");
            rows=List.copyOf(byId.values());
        }
        try (var dataset=PlinkBedDataset.open(bed,byId.keySet())) {
            int[] samples=sampleRows(dataset.samples(),keep);
            if (samples.length<10) throw new IOException("BridgePRS needs at least ten reference individuals to estimate LD");
            Map<String,PlinkBedDataset.Variant> metadata=new HashMap<>();
            for (var v:dataset.selectedVariants()) metadata.put(v.id(),v);
            int n=rows.size(); double[][] x=new double[n][samples.length], covariance=new double[n][n];
            var data=new ArrayList<Variant>();
            for (int j=0;j<n;j++) {
                Variant v=rows.get(j);var m=metadata.get(v.id());
                int flip=orientation(m.allele1(),m.allele2(),v.effect(),v.reference(),strand);
                if (flip==0) warnings.add("Reference alleles do not match " + v.id() + "; the paper-era LD function sets its dosages to zero.");
                double[] dosage=dataset.readAllele1Dosages(m); double sum=0;int observed=0;
                for (int i=0;i<samples.length;i++) {
                    double g=dosage[samples[i]];
                    g=flip==0?0:flip<0?2-g:g;
                    x[j][i]=g;
                    if (Double.isFinite(g)) {sum+=g;observed++;}
                }
                if (observed==0) throw new IOException("All reference genotypes missing for "+v.id());
                data.add(new Variant(v.id(),v.effect(),v.reference(),v.beta(),sum/(2*observed)));
            }
            for(int i=0;i<n;i++) for(int j=0;j<=i;j++) {
                int count=0; double a=0,b=0,ab=0;
                for(int k=0;k<samples.length;k++) if(Double.isFinite(x[i][k])&&Double.isFinite(x[j][k])) {
                    double di=x[i][k]-a, dj=x[j][k]-b;
                    count++;a+=di/count;b+=dj/count;ab+=di*(x[j][k]-b);
                }
                if(count<2) throw new IOException("Fewer than two paired observations for "+rows.get(i).id()+" and "+rows.get(j).id());
                covariance[i][j]=covariance[j][i]=ab/(count-1);
            }
            return new Locus(data,new Array2DRowRealMatrix(covariance,false));
        }
    }
}
