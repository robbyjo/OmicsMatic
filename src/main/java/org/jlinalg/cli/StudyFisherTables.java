/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.stats.FisherTables;

/** Long-form counts with explicit zeros. Preserve table, row and column identities. */
final class StudyFisherTables {
    private StudyFisherTables() {}
    private record Cell(String row,String column) {}
    private static final class Table {
        final Set<String> rows=new LinkedHashSet<>(), columns=new LinkedHashSet<>();
        final Map<Cell,Integer> values=new HashMap<>();
        int n;
        void add(String[] f,int line) throws IOException {
            int v;
            try {
                v=Integer.parseInt(f[3]);
                if (v<0 || !Integer.toString(v).equals(f[3])) throw new NumberFormatException();
            } catch (NumberFormatException ex) {
                throw new IOException("COUNT must be a nonnegative integer in plain notation on line "+line);
            }
            if (values.putIfAbsent(new Cell(f[1],f[2]),v)!=null)
                throw new IOException("Repeated TABLE, ROW and COLUMN on line "+line+". Supply one count per cell");
            rows.add(f[1]);
            columns.add(f[2]);
            if (v>FisherTables.MAX_TOTAL-n || rows.size()>FisherTables.MAX_DIMENSION ||
                    columns.size()>FisherTables.MAX_DIMENSION)
                throw new VariantScoreAnalysis.Unavailable("Table "+f[0]+" exceeds the native size limit. "+
                        "Use a suitable exact test for the full table. Do not divide the observations");
            n+=v;
        }
        int[][] matrix(String name) throws IOException {
            if (rows.size()<2 || columns.size()<2)
                throw new IOException("Need at least two rows and two columns for "+name);
            int[][] result=new int[rows.size()][columns.size()];
            int i=0;
            for (String row:rows) {
                int j=0;
                for (String col:columns) {
                    Integer v=values.get(new Cell(row,col));
                    if (v==null) throw new IOException("Missing cell in "+name+" at "+row+", "+col+
                            ". Supply every cell, including explicit zeros");
                    result[i][j++]=v;
                }
                i++;
            }
            return result;
        }
    }

    private static Map<String,Table> read(Path input) throws IOException {
        var tables=new LinkedHashMap<String,Table>();
        try (var in=FollowupSupport.textReader(input)) {
            if (!"TABLE\tROW\tCOLUMN\tCOUNT".equals(in.readLine()))
                throw new IOException("Require TABLE ROW COLUMN COUNT, in order, separated by tabs");
            int line=1;
            long chars=0;
            for (String s;(s=in.readLine())!=null;) {
                line++;
                chars+=s.length();
                if (line>500001 || chars>32_000_000)
                    throw new VariantScoreAnalysis.Unavailable("Split the batch between complete tables. "+
                            "Limit input to 500000 cells and 32 million characters");
                var f=s.split("\t",-1);
                if (f.length!=4) throw new IOException("Expected four tab-separated fields on line "+line);
                for (int i=0;i<3;i++) {
                    if (f[i].isBlank() || !f[i].equals(f[i].strip()) || f[i].contains("\uFFFD")
                            || f[i].codePoints().anyMatch(Character::isISOControl))
                        throw new IOException("Check labels and UTF-8 on line "+line);
                }
                tables.computeIfAbsent(f[0],k->new Table()).add(f,line);
            }
        }
        if (tables.isEmpty()) throw new IOException("No tables to analyze");
        return tables;
    }

    static void run(Path input,Path dir,Map<String,String> opts,Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        int limit=FollowupSupport.integer(opts,"max-work",FisherTables.DEFAULT_WORK,1,Integer.MAX_VALUE);
        var tables=read(input);
        manifest.put("tables",tables.size());
        manifest.put("max_work_per_table",limit);
        manifest.put("two_sided_ordering","conditional probability <= observed, exact integer comparison");
        int skipped=0;
        try (var stats=Files.newBufferedWriter(dir.resolve("fisher.tsv"));
             var audit=Files.newBufferedWriter(dir.resolve("work.tsv"));
             var weights=Files.newBufferedWriter(dir.resolve("weights.tsv"))) {
            stats.write("TABLE\tROWS\tCOLUMNS\tN\tP\tLOG_P\tOBSERVED_P\tLOG_OBSERVED_P\tSTATUS\n");
            audit.write("TABLE\tACTIVE_ROWS\tACTIVE_COLUMNS\tWORK\tSTATES\tCOLLAPSED\n");
            weights.write("TABLE\tTAIL\tOBSERVED\tDENOMINATOR\n");
            for (var entry:tables.entrySet()) {
                String id=entry.getKey();
                Table t=entry.getValue();
                int[][] matrix=t.matrix(id);
                var rr=new BitSet();
                var cc=new BitSet();
                for (int i=0;i<matrix.length;i++)
                    for (int j=0;j<matrix[i].length;j++)
                        if (matrix[i][j]>0) {rr.set(i); cc.set(j);}
                int ar=rr.cardinality(), ac=cc.cardinality();
                String prefix=id+"\t"+t.rows.size()+"\t"+t.columns.size()+"\t"+t.n+"\t";
                String active=id+"\t"+ar+"\t"+ac+"\t";
                if (ar<2 || ac<2) {
                    skipped++;
                    warnings.add("NO_RESULT. "+id+" has fewer than two positive margins on an axis. "+
                            "Check the original groups. No test is informative.");
                    stats.write(prefix+"NA\tNA\tNA\tNA\tNO_RESULT\n");
                    audit.write(active+"0\t0\t0\n");
                    weights.write(id+"\tNA\tNA\tNA\n");
                    continue;
                }
                if (ar<t.rows.size() || ac<t.columns.size())
                    warnings.add("WARNING. "+id+" has an all-zero margin. See active dimensions in work.tsv.");
                FisherTables.Result r;
                try {
                    r=FisherTables.test(matrix,limit);
                } catch (FisherTables.Limit ex) {
                    throw new VariantScoreAnalysis.Unavailable("No exact result for "+id+". "+ex.getMessage()+
                            ". Retry other complete tables separately. No approximation was used");
                }
                double p=r.probability(), observed=r.observedProbability();
                if (observed==0 || p==0)
                    warnings.add("WARNING. "+id+" has numeric underflow. Use natural logs or weights.tsv for exact ratios.");
                if (p==1 && !r.tail().equals(r.denominator()))
                    warnings.add("WARNING. "+id+" rounded to P=1. Check the exact fraction in weights.tsv.");
                stats.write(prefix+p+"\t"+r.logProbability()+"\t"+observed+"\t"+r.logObservedProbability()+"\tOK\n");
                audit.write(active+r.work()+"\t"+r.states()+"\t"+r.collapsed()+"\n");
                weights.write(id+"\t"+r.tail()+"\t"+r.observed()+"\t"+r.denominator()+"\n");
            }
        }
        manifest.put("no_result",skipped);
    }
}
