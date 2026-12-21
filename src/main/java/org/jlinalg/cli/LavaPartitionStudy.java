/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Reconcile separately partitioned chromosome X panels with the R051 locus file. */
final class LavaPartitionStudy {
    private LavaPartitionStudy() {}

    private record Interval(int first, int last, String origin) {}

    private static void append(List<Interval> list, LavaPartition.Result r, String source) {
        int start = r.first();
        for (var cut : r.cuts()) {
            list.add(new Interval(start,cut.bp()-1,source));
            start = cut.bp();
        }
        list.add(new Interval(start,r.last()-1,source));
    }

    private static void ratio(TableWriter table, String source, int x, int autosomes) throws IOException {
        double phi = (double)x/autosomes;
        table.printRecord(source,x,autosomes,phi,2*phi,phi,1.5*phi,phi/2,phi/4,3*phi/8);
    }

    static void report(Map<String,String> options, Path dir, Map<String,Object> m, List<String> warnings,
                       LavaPartition.Result nonpar, LavaPartition.Result par1, LavaPartition.Result par2)
            throws IOException {
        if (nonpar.samples()!=263 || nonpar.female()!=263 || par1.samples()!=489 || par2.samples()!=489
                || !Set.of("X","23").contains(nonpar.chromosome())
                || !par1.chromosome().equals("XY") || !par2.chromosome().equals("XY")
                || nonpar.cuts().size()!=70 || par1.cuts().size()!=3 || !par2.cuts().isEmpty()
                || par1.last()>=nonpar.first() || nonpar.last()>=par2.first())
            throw new IOException("For R051 use the original X female and separate XY PAR1 and PAR2 prefixes in build 37");
        var expected = new ArrayList<Interval>();
        append(expected,par1,"computed_PAR1");
        append(expected,nonpar,"computed_nonPAR");
        // External interval from the study's final table. The short PAR2 panel
        // alone cannot imply these endpoints, even though it fits inside them.
        expected.add(new Interval(154931044,155260560,"supplied_PAR2"));
        var supplied = expected.get(expected.size()-1);
        if (par2.first()<supplied.first || par2.last()>supplied.last)
            throw new IOException("PAR2 markers fall outside the published interval");
        Pin loci = input(options,"loci");
        m.put("loci_sha256",loci.sha256());
        int autosomes = 0, x = 0, previous = 0, stop = 0, ordinal = 0;
        try (var file = open(loci.path(),"LOC","CHR","START","STOP");
             var summary = output(dir,"verified-X.tsv","LOC","CHR","START","STOP","origin")) {
            for (var row : file) {
                int id = positive(field(row,"LOC"),"LOC");
                int chr = positive(field(row,"CHR"),"CHR");
                int lo = positive(field(row,"START"),"START");
                int hi = positive(field(row,"STOP"),"STOP");
                if (id!=++ordinal || hi<lo || chr<previous || chr>previous+1 || chr>23
                        || (previous==chr && lo<=stop))
                    throw new IOException("Supply the complete ordered R051 locus file. Check row "+ordinal);
                previous = chr;
                stop = hi;
                if (chr<=22) { autosomes++; continue; }
                if (x>=expected.size() || expected.get(x).first!=lo || expected.get(x).last!=hi)
                    throw new IOException("R051 chromosome X interval disagrees at LOC "+id+". Verify panels and coordinates");
                summary.printRecord(id,chr,lo,hi,expected.get(x++).origin);
            }
        }
        loci.check();
        if (autosomes!=2495 || x!=expected.size()) throw new IOException("Expected all 2,495 autosomal and 76 X loci");
        m.put("generated_X",x-1);
        m.put("supplied_X",1);
        warnings.add("PAR2 has no accepted split. Its single interval comes from the supplied locus file. "
                +"The PAR panels have no documented sample sex in the original FAM files.");
        warnings.add("The paper reports 2,479 autosomal blocks after MHC exclusion. Table S8 and the complete file "
                +"contain 2,495. The 16 omitted IDs are unspecified. Verify your own exclusions. "
                +"The predicted values use LD block counts and do not estimate observed heritability.");
        try (var table = output(dir,"influence.tsv","basis","X","autosomes","phi",
                "X_AA_male","X_AA_female","X_AA_combined","X_A_male","X_A_female","X_A_combined")) {
            ratio(table,"complete_file",x,autosomes);
            ratio(table,"reported_excluding_MHC",x,2479);
            if (options.containsKey("exclude")) {
                Pin f = input(options,"exclude");
                m.put("exclude_sha256",f.sha256());
                var dropped = new HashSet<Integer>();
                try (var file = open(f.path(),"LOC")) {
                    if (file.getHeaderNames().size()!=1) throw new IOException("Supply only the LOC column");
                    for (var row : file) {
                        int id = positive(field(row,"LOC"),"LOC");
                        if (id>autosomes || !dropped.add(id))
                            throw new IOException("Exclude distinct autosomal LOC values only");
                    }
                }
                f.check();
                if (dropped.isEmpty() || dropped.size()==autosomes)
                    throw new IOException("Specify at least one exclusion and leave at least one autosomal locus");
                ratio(table,"user_exclusions",x,autosomes-dropped.size());
            }
        }
    }
}
