/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.TreeMap;
import jdistlib.Normal;

final class LdlinkTables {
    private LdlinkTables() {}

    static String display(double value, int precision) {
        if (!Double.isFinite(value)) return "NA";
        BigDecimal rounded = new BigDecimal(value).setScale(precision,RoundingMode.HALF_EVEN).stripTrailingZeros();
        String text = rounded.toPlainString();
        return rounded.scale()<=0 ? text+".0" : text;
    }

    private static String raw(double v) {
        return Double.isFinite(v) ? Double.toString(v) : "NA";
    }

    static void pair(Path out, LdlinkCli.Entry first, LdlinkCli.Entry second, List<String> warnings) throws IOException {
        var a=first.marker();var b=second.marker();
        var stats=LdlinkrProxyVcf.compare(first.site(),second.site());
        long n=stats.chromosomes();
        if (n==0) throw new VariantScoreAnalysis.Unavailable("No paired reference chromosomes. Check phased GT and the selected population");
        if (!Double.isFinite(stats.r2())) warnings.add("The paired chromosomes are monomorphic at one or both variants. Counts are available; LD and its significance are undefined.");
        String[] aLabels={a.label(false),a.label(true)}, bLabels={b.label(false),b.label(true)};
        long[] counts={stats.h00(),stats.h01(),stats.h10(),stats.h11()};
        double chisq=n*stats.r2();
        double p=2*(1-Normal.cumulative(Math.sqrt(chisq),0,1,true,false));
        String pText=Double.isFinite(p) && p<.0001 ? "<0.0001" : display(p,4);
        try (var f=VariantScoreAnalysis.output(out,"pair.tsv","variant1","variant2","coordinate1","coordinate2",
                "ref1","alt1","ref2","alt2","n00","n01","n10","n11","chromosomes","dprime","r2","chisq","p",
                "correlated_alleles","dprime_full","r2_full","chisq_full","p_full")) {
            f.printRecord(first.id(),second.id(),a.coordinate(),b.coordinate(),a.ref(),a.alt(),b.ref(),b.alt(),
                    stats.h00(),stats.h01(),stats.h10(),stats.h11(),n,display(Math.abs(stats.signedDprime()),4),display(stats.r2(),4),
                    display(chisq,4),pText,stats.correlated(aLabels[0],aLabels[1],bLabels[0],bLabels[1]),
                    raw(Math.abs(stats.signedDprime())),raw(stats.r2()),raw(chisq),raw(p));
        }
        List<Integer> order=new ArrayList<>(List.of(0,1,2,3));
        order.sort(Comparator.<Integer>comparingLong(i->counts[i]).reversed()
                .thenComparing(i->aLabels[i/2]).thenComparing(i->bLabels[i%2]));
        try (var f=VariantScoreAnalysis.output(out,"haplotypes.tsv","allele1","allele2","count","frequency")) {
            for (int i:order) f.printRecord(aLabels[i/2],bLabels[i%2],counts[i],display((double)counts[i]/n,3));
        }
        try (var f=VariantScoreAnalysis.output(out,"alleles.tsv","variant","allele","count","frequency")) {
            for (int i=0;i<2;i++) {
                long v=counts[2*i]+counts[2*i+1];
                f.printRecord(first.id(),aLabels[i],v,display((double)v/n,3));
            }
            for (int i=0;i<2;i++) {
                long v=counts[i]+counts[i+2];
                f.printRecord(second.id(),bLabels[i],v,display((double)v/n,3));
            }
        }
    }

    // NCI groups matrix counts by unseparated allele-label strings in lexical order.
    static LdlinkrProxyStats matrixStats(LdlinkrProxyVcf.Marker first, LdlinkrProxyVcf.Marker second,
                                         LdlinkrProxyStats counts) throws IOException {
        String a=first.label(false),b=first.label(true),c=second.label(false),d=second.label(true);
        if (a.length()==1 && b.length()==1 && c.length()==1 && d.length()==1) return counts;
        var combinations=new TreeMap<String,Long>();
        combinations.put(a+c,counts.h00());combinations.put(a+d,counts.h01());
        combinations.put(b+c,counts.h10());combinations.put(b+d,counts.h11());
        if (combinations.size()!=4) throw new IOException("NCI matrix allele labels collide at "+first.coordinate()+" and "+second.coordinate()
                +". Use LDpair for these alleles or select unambiguous biallelic variants");
        var cts=combinations.values().iterator();
        return LdlinkrProxyStats.fromCounts(cts.next(),cts.next(),cts.next(),cts.next());
    }

    static void matrix(Path out, List<LdlinkCli.Entry> entries, List<String> warnings) throws IOException {
        int n=entries.size();
        double[][] r2=new double[n][],dprime=new double[n][];
        long undefined=0,withChromosomes=0;
        for (int i=0;i<n;i++) {
            r2[i]=new double[n-i];dprime[i]=new double[n-i];
            var a=entries.get(i);
            for (int j=i;j<n;j++) {
                var b=entries.get(j);
                var c=LdlinkrProxyVcf.compare(a.site(),b.site());
                if (c.chromosomes()>0) withChromosomes++;
                var stats=matrixStats(a.marker(),b.marker(),c);
                r2[i][j-i]=stats.r2();
                dprime[i][j-i]=Math.abs(stats.signedDprime());
                if (!Double.isFinite(stats.r2())) undefined++;
            }
        }
        if (withChromosomes==0) throw new VariantScoreAnalysis.Unavailable("No phased chromosomes remain at the selected markers. Check GT and population membership");
        if (undefined>0) warnings.add(undefined+" upper-triangle cells (including the diagonal) have no variation or no jointly called chromosomes. Their reported LD is NA.");
        writeMatrix(out.resolve("r2.tsv"),entries,r2);
        writeMatrix(out.resolve("dprime.tsv"),entries,dprime);
    }

    private static void writeMatrix(Path file,List<LdlinkCli.Entry> entries,double[][] values) throws IOException {
        try (BufferedWriter writer=Files.newBufferedWriter(file)) {
            writer.write("RS_number");
            for (var entry:entries) { writer.write('\t');writer.write(entry.id()); }
            writer.write('\n');
            for (int i=0;i<entries.size();i++) {
                writer.write(entries.get(i).id());
                for (int j=0;j<entries.size();j++) {
                    writer.write('\t');
                    writer.write(display(values[Math.min(i,j)][Math.abs(i-j)],3));
                }
                writer.write('\n');
            }
        }
    }
}
