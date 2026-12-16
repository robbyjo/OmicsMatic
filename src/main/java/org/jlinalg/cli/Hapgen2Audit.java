/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.Closeable;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.StringTokenizer;

/** Aligned Oxford legend/haplotype rows, in reference allele orientation. */
final class Hapgen2Audit {
    private Hapgen2Audit() {}
    record Marker(String id, long bp, String a0, String a1) {}
    private record Observed(Marker marker, int n, int n00, int n01, int n11, long[] bits) {
        int ones() { return n01 + 2*n11; }
    }
    private record Pair(Observed primary, Observed comparison) {}

    static void audit(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        boolean second = opts.containsKey("comparison-haps");
        if (second != opts.containsKey("comparison-legend")) throw new IOException("Supply both comparison files together");
        int window = FollowupSupport.integer(opts,"ld-window",1,0,Integer.MAX_VALUE);
        var recent = new ArrayDeque<Pair>();
        long markers=0, pairs=0, swapped=0, undefined=0;
        try (var first=open(opts,""); var other=second ? open(opts,"comparison-") : null;
             var frequencies=Files.newBufferedWriter(dir.resolve("frequencies.tsv"));
             var ld=Files.newBufferedWriter(dir.resolve("ld.tsv"))) {
            frequencies.write("marker\tposition\ta0\ta1\tpanel\thaplotypes\tdiploids\tn00\tn01\tn11\ta1_count\ta1_frequency\tmaf\talleles_reversed\n");
            ld.write("marker1\tposition1\tmarker2\tposition2\tpanel\thaplotypes\th00\th01\th10\th11\tD\tsigned_Dprime\tr\tr2\n");
            while (true) {
                Observed left=first.next(), right=second?other.next():null;
                if (left==null && right==null) break;
                if (left==null || second && right==null) throw new IOException("Comparison and primary marker counts differ");
                boolean reverse=false;
                if (second) {
                    Marker a=left.marker, b=right.marker;
                    if (!a.id.equals(b.id) || a.bp!=b.bp) throw new IOException("Unmatched marker/order at " + a.id);
                    if (a.a0.equals(b.a1) && a.a1.equals(b.a0)) {
                        reverse=true; swapped++;
                        for (int i=0;i<right.bits.length;i++) right.bits[i]=~right.bits[i];
                        int tail=right.n & 63;
                        if (tail!=0) right.bits[right.bits.length-1] &= (1L<<tail)-1;
                        right=new Observed(a,right.n,right.n11,right.n01,right.n00,right.bits);
                    } else if (!a.a0.equals(b.a0) || !a.a1.equals(b.a1)) {
                        throw new IOException("Incompatible allele labels at " + a.id + "; supply same-strand alleles");
                    }
                }
                frequency(frequencies,left,"primary",false);
                if (second) frequency(frequencies,right,"comparison",reverse);
                for (var prior:recent) {
                    if (!pair(ld,prior.primary,left,"primary")) undefined++;
                    if (second && !pair(ld,prior.comparison,right,"comparison")) undefined++;
                    pairs++;
                }
                if (window>0) {
                    if (recent.size()==window) recent.removeFirst();
                    recent.addLast(new Pair(left,right));
                }
                markers++;
            }
            if (markers==0) throw new VariantScoreAnalysis.Unavailable("Empty Oxford panel");
            manifest.put("primary_diploids",first.width/2);
            if (second) manifest.put("comparison_diploids",other.width/2);
        }
        if (undefined>0) warnings.add("Standardized LD is undefined in " + undefined + " panel-pair rows with a fixed marker. Counts and D are available in ld.tsv.");
        if (swapped>0) warnings.add("Recoded " + swapped + " comparison markers to the primary legend's allele orientation.");
        manifest.put("markers",markers); manifest.put("pairs_per_panel",pairs); manifest.put("ld_window_marker_steps",window);
        manifest.put("reversed_comparison_markers",swapped); manifest.put("undefined_ld_rows",undefined);
    }

    private static Panel open(Map<String,String> opts,String prefix) throws IOException {
        return new Panel(Path.of(FollowupSupport.required(opts,prefix+"haps")),Path.of(FollowupSupport.required(opts,prefix+"legend")));
    }

    private static final class Panel implements Closeable {
        final BufferedReader haps, legend;
        final HashSet<String> ids=new HashSet<>();
        int width;
        long last;
        Panel(Path hapFile, Path legendFile) throws IOException {
            legend=FollowupSupport.textReader(legendFile);
            try {
                String header=legend.readLine();
                if (header==null || new StringTokenizer(header).countTokens()!=4 || !Character.isLetter(header.strip().charAt(0)))
                    throw new IOException("Missing four-column SNP legend header");
                haps=FollowupSupport.textReader(hapFile);
            } catch (IOException ex) { legend.close(); throw ex; }
        }
        Observed next() throws IOException {
            String meta=legend.readLine(), data=haps.readLine();
            if (meta==null && data==null) return null;
            if (meta==null || data==null) throw new IOException("Haplotypes and legend lengths differ");
            String[] f=meta.strip().split("\\s+");
            if (f.length!=4 || f[0].isEmpty() || f[0].equals(".") || !ids.add(f[0]) || f[2].equals(f[3]))
                throw new IOException("Expected unique locus ID, position and two distinct alleles per legend row");
            long bp=Long.parseLong(f[1]);
            if (bp<=last) throw new IOException("Oxford legend positions must be positive, unique and increasing at " + f[0]);
            last=bp;
            var tokens=new StringTokenizer(data);
            int n=tokens.countTokens();
            if (n==0 || (n&1)!=0 || width!=0 && width!=n)
                throw new IOException("Expected a constant even width of ordered diploid haplotype columns at " + f[0]);
            width=n;
            long[] bits=new long[(int)((n+63L)/64)];
            int n00=0, n01=0, n11=0;
            for (int i=0; i<n; i+=2) {
                int first=bit(tokens.nextToken(),f[0]), second=bit(tokens.nextToken(),f[0]);
                bits[i>>>6] |= (long)first<<(i&63);
                bits[(i+1)>>>6] |= (long)second<<((i+1)&63);
                switch (first+second) { case 0 -> n00++; case 1 -> n01++; default -> n11++; }
            }
            return new Observed(new Marker(f[0],bp,f[2],f[3]),n,n00,n01,n11,bits);
        }
        private static int bit(String value,String id) throws IOException {
            if (value.equals("0")) return 0;
            if (value.equals("1")) return 1;
            throw new IOException("Invalid/missing haplotype allele at " + id + "; HAPGEN2 requires 0/1");
        }
        @Override public void close() throws IOException { try { haps.close(); } finally { legend.close(); } }
    }

    private static void frequency(BufferedWriter out, Observed row, String name, boolean reverse) throws IOException {
        var m=row.marker;
        double frequency=(double)row.ones()/row.n;
        out.write(m.id+"\t"+m.bp+"\t"+m.a0+"\t"+m.a1+"\t"+name+"\t"+row.n+"\t"+row.n/2+"\t"
                +row.n00+"\t"+row.n01+"\t"+row.n11+"\t"+row.ones()+"\t"+frequency+"\t"+Math.min(frequency,1-frequency)+"\t"+reverse+"\n");
    }
    private static boolean pair(BufferedWriter out,Observed a,Observed b,String name) throws IOException {
        int both=0;
        for (int i=0;i<a.bits.length;i++) both+=Long.bitCount(a.bits[i]&b.bits[i]);
        int h10=a.ones()-both, h01=b.ones()-both, h00=a.n-h10-h01-both;
        var stats=LdlinkrProxyStats.fromCounts(h00,h01,h10,both);
        double d=((double)h00*both-(double)h01*h10)/((double)a.n*a.n);
        double r=Math.copySign(Math.sqrt(stats.r2()),d);
        out.write(a.marker.id+"\t"+a.marker.bp+"\t"+b.marker.id+"\t"+b.marker.bp+"\t"+name+"\t"+a.n+"\t"
                +h00+"\t"+h01+"\t"+h10+"\t"+both+"\t"+d+"\t"+value(stats.signedDprime())+"\t"+value(r)+"\t"+value(stats.r2())+"\n");
        return Double.isFinite(r);
    }
    private static String value(double x) { return Double.isFinite(x)?Double.toString(x):"NA"; }
}
