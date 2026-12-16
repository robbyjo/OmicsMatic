/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.differential.EdgeRLog2;

/** Operates on frozen gene-citation snapshots using OncoScore 1.30.0 semantics. */
final class OncoScoreNative {
    static final String HELP = """
            oncoscore score --counts FILE --out NEW [--log-base 2|e|5|10] [--minimum-citations N|NA]
              [--cutoff N|NA] [--filter-invalid true|false]
            oncoscore combine --counts FILE --genes ONE_GENE_PER_LINE --name NEW_LABEL --out NEW
            Supply gene, CitationsGene and CitationsGeneInCancer as TSV columns (plain or gzip).
            Add a leading timepoint column for dated matrices. Use NA for missing counts.
            scores.tsv preserves source order; ranking.tsv ranks within each timepoint.
            Default minimum 0, logarithm base 2, cluster 1 only for scores strictly above 21.09.
            combine sums the specified rows independently within each matrix and writes counts.tsv.
            """;
    private static final String SCORE_COLUMNS = OncoScoreCounts.COLUMNS +
            "\tPercCit\talpha\t1/alpha\tPercCit*1/alpha\tOncoScore\tClustering";

    private OncoScoreNative() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length<=1 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        String op=args[0];
        try {
            boolean combined=op.equals("combine");
            if (!combined && !op.equals("score")) throw new IOException("Unknown OncoScore operation "+op);
            var keys=combined ? Set.of("counts","genes","name","out") :
                    Set.of("counts","out","log-base","minimum-citations","cutoff","filter-invalid");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("oncoscore",op,opts,out,err,(work,manifest,warnings)->{
                var file=Path.of(FollowupSupport.required(opts,"counts"));
                if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply a frozen gene citation count table");
                var data=OncoScoreCounts.read(file);
                manifest.put("counts_sha256",FollowupSupport.hash(file));
                manifest.put("dated_counts",data.dated);
                if (combined) combine(data,opts,work,manifest,warnings);
                else score(data,opts,work,manifest,warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()); return 2;
        }
    }

    private record Parameters(String base,double minimum,double cutoff,boolean removeInvalid) {
        static Parameters read(Map<String,String> opts) throws IOException {
            String base=opts.getOrDefault("log-base","2");
            if (!Set.of("2","e","5","10").contains(base)) throw new IOException("--log-base must be 2, e, 5 or 10");
            String filter=opts.getOrDefault("filter-invalid","true");
            if (!filter.equals("true") && !filter.equals("false")) throw new IOException("--filter-invalid must be true or false");
            return new Parameters(base,threshold(opts.getOrDefault("minimum-citations","0")),
                    threshold(opts.getOrDefault("cutoff","21.09")),Boolean.parseBoolean(filter));
        }
        private static double threshold(String value) throws IOException {
            if (value.equals("NA")) return Double.NaN;
            try {
                double n=Double.parseDouble(value);
                if (Double.isFinite(n)) return n;
            } catch (NumberFormatException ignored) {
                // Attach the original token to the diagnostic below.
            }
            throw new IOException("Expected a finite threshold or NA, received "+value);
        }
        double log(double n) {
            return switch(base) {
                case "2" -> EdgeRLog2.value(n);
                case "e" -> Math.log(n);
                case "5" -> Math.log(n)/Math.log(5);
                case "10" -> Math.log10(n);
                default -> throw new IllegalStateException(base);
            };
        }
    }

    private record Result(OncoScoreCounts.Row row,double percent,double alpha,double inverse,
                          double weighted,double score,String cluster) {}

    private static Result calculate(OncoScoreCounts.Row row,Parameters p) {
        Long total=row.total(), cancer=row.cancer();
        double percent=total==null || total<=1 || cancer==null || cancer==-1 ? 0 : cancer*100.0/total;
        double alpha=0, inverse=0, weighted=0, score=0;
        double minimum=Double.isNaN(p.minimum) ? 0 : p.minimum;
        if (total!=null && total>1 && total>minimum) {
            alpha=p.log(total);
            inverse=1/alpha;
            weighted=percent*inverse;
            score=percent-weighted;
        }
        String cluster=Double.isNaN(p.cutoff) ? "NA" : score>p.cutoff ? "1" : "0";
        return new Result(row,percent,alpha,inverse,weighted,score,cluster);
    }

    private static String exclusion(OncoScoreCounts.Row row,Parameters p) throws IOException {
        if (row.total()==null) {
            if (p.removeInvalid) return "missing_total";
            if (!Double.isNaN(p.minimum))
                throw new IOException("OncoScore 1.30.0 cannot retain a missing total with a numeric minimum. Use --filter-invalid true or --minimum-citations NA");
        } else {
            if (p.removeInvalid && row.total()>1 && row.cancer()==null) return "missing_cancer_count";
            if (row.total()<p.minimum) return "below_minimum";
        }
        return null;
    }

    private static VariantScoreAnalysis.TableWriter output(Path dir,String file,boolean dated,String fields) throws IOException {
        return VariantScoreAnalysis.output(dir,file,((dated ? "timepoint\t" : "")+fields).split("\t"));
    }

    private static void write(VariantScoreAnalysis.TableWriter writer,boolean dated,String time,Object... values) throws IOException {
        if (!dated) { writer.printRecord(values); return; }
        var withDate=new Object[values.length+1];
        withDate[0]=time;
        System.arraycopy(values,0,withDate,1,values.length);
        writer.printRecord(withDate);
    }
    private static void score(OncoScoreCounts data,Map<String,String> opts,Path work,
                              Map<String,Object> manifest,List<String> warnings) throws IOException {
        Parameters p=Parameters.read(opts);
        int retained=0, removed=0, unusual=0;
        try (var scores=output(work,"scores.tsv",data.dated,SCORE_COLUMNS);
             var ranking=output(work,"ranking.tsv",data.dated,"rank\tgene\tOncoScore\tClustering");
             var excluded=output(work,"excluded.tsv",data.dated,"gene\treason")) {
            for (var group : data.groups.entrySet()) {
                String time=group.getKey();
                var results=new ArrayList<Result>();
                for (var row : group.getValue().values()) {
                    if (row.total()!=null && row.cancer()!=null && (row.cancer()>row.total() || row.cancer() < -1 || row.total() < -1)) unusual++;
                    String reason=exclusion(row,p);
                    if (reason!=null) {
                        write(excluded,data.dated,time,row.gene(),reason);
                        removed++;
                        continue;
                    }
                    var r=calculate(row,p);
                    write(scores,data.dated,time,row.gene(),OncoScoreCounts.field(row.total()),OncoScoreCounts.field(row.cancer()),
                            r.percent,r.alpha,r.inverse,r.weighted,r.score,r.cluster);
                    results.add(r);
                    retained++;
                }
                results.sort(Comparator.comparingDouble(Result::score).reversed());
                int rank=0;
                double previous=Double.NaN;
                for (int i=0;i<results.size();i++) {
                    var r=results.get(i);
                    if (r.score!=previous) rank=i+1;
                    write(ranking,data.dated,time,rank,r.row.gene(),r.score,r.cluster);
                    previous=r.score;
                }
            }
        }
        if (removed>0) warnings.add(removed+" rows were excluded. See excluded.tsv for the source-specific reason.");
        if (retained==0) warnings.add("No count row passed the requested filters.");
        if (unusual>0) warnings.add(unusual+" rows had counts outside the usual query range. The original arithmetic is preserved; review the input snapshot.");
        if (Double.isNaN(p.cutoff)) warnings.add("The cutoff is NA. The source reports no cluster assignment.");
        manifest.put("log_base",p.base);
        manifest.put("retained",retained);
        manifest.put("excluded",removed);
    }

    private static void combine(OncoScoreCounts data,Map<String,String> opts,Path work,
                                Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,"genes"));
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply one gene per line for combination");
        var selected=new LinkedHashSet<String>();
        try (var input=IbdSegments.reader(path)) {
            for (String gene;(gene=input.readLine())!=null;) {
                if (gene.isBlank() || gene.contains("\t")) throw new IOException("Expected exactly one gene label per line");
                selected.add(gene);
            }
        }
        if (selected.isEmpty() || data.groups.isEmpty()) throw new IOException("Combination requires at least one gene and count matrix");
        String name=FollowupSupport.required(opts,"name");
        if (name.isBlank() || name.chars().anyMatch(Character::isISOControl)) throw new IOException("Invalid combined gene label");
        try (var counts=output(work,"counts.tsv",data.dated,OncoScoreCounts.COLUMNS)) {
            for (var group : data.groups.entrySet()) {
                var rows=group.getValue();
                if (rows.containsKey(name) && !selected.contains(name))
                    throw new IOException("Combined label collides with an unselected gene: "+name);
                Long total=0L, cancer=0L;
                for (String gene : selected) {
                    var row=rows.get(gene);
                    if (row==null) throw new IOException("Gene absent from a count matrix: "+gene);
                    total=OncoScoreCounts.sum(total,row.total());
                    cancer=OncoScoreCounts.sum(cancer,row.cancer());
                }
                for (var row : rows.values()) if (!selected.contains(row.gene()))
                    write(counts,data.dated,group.getKey(),row.gene(),OncoScoreCounts.field(row.total()),OncoScoreCounts.field(row.cancer()));
                write(counts,data.dated,group.getKey(),name,OncoScoreCounts.field(total),OncoScoreCounts.field(cancer));
            }
        }
        manifest.put("combined_distinct_genes",selected.size());
        manifest.put("genes_sha256",FollowupSupport.hash(path));
        warnings.add("Combined rows are sums of citation counts. A publication mentioning multiple selected genes can contribute more than once.");
    }
}
