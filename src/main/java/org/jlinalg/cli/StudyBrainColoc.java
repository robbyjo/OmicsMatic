/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.coloc.BrainProbeColoc;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P183 prejoined QTL/GWAS input. All grouping, ties and N2 handling follow input order. */
final class StudyBrainColoc {
    private StudyBrainColoc() {}
    private static final String[] COLUMNS = ("SNP Chr BP A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation "
            + "b se p freq2 beta2 se2 p2 N2 minorAF").split(" ");

    private record Row(long line,String snp,double f,double b,double se,double p,
                       double b2,double se2,double p2,String n2) {}
    private record Probe(String gene,String chr,String bp,List<Row> rows) {}

    static void run(Pin pin,Path dir,Map<String,String> opts,Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String source = FollowupSupport.required(opts,"source");
        var extra = new HashSet<>(opts.keySet());
        extra.removeAll(Set.of("source","input","out"));
        manifest.put("profile","P183");
        manifest.put("source",source);
        if (source.equals("p183")) {
            if (!extra.isEmpty()) throw new IOException("Omit sample sizes for the published workbook");
            StudyBrainWorkbook.run(pin.path(),dir,warnings);
            return;
        }
        boolean cc = source.equals("case-control");
        if (!cc && !source.equals("quantitative"))
            throw new IOException("Use --source quantitative, case-control or p183");
        int qtlN = positive(opts.getOrDefault("qtl-n","2865"),"qtl-n");
        extra.remove("qtl-n");
        double total;
        if (cc) {
            if (!extra.equals(Set.of("cases","controls")))
                throw new IOException("Supply --cases and --controls only for the GWAS size");
            int cases = positive(opts.get("cases"),"cases"), controls = positive(opts.get("controls"),"controls");
            manifest.put("cases",cases);
            manifest.put("controls",controls);
            total = (double) cases + controls;
        } else {
            if (!extra.equals(Set.of("gwas-n")))
                throw new IOException("Supply --gwas-n for a quantitative GWAS. Set 0 only to reproduce N2 carryover");
            total = opts.get("gwas-n").equals("0") ? 0 : positive(opts.get("gwas-n"),"gwas-n");
        }
        manifest.put("qtl_n",qtlN);
        manifest.put("gwas_n_argument",total);
        manifest.put("coloc_comparator","5.1.0");
        manifest.put("study_code","LiChen1990/lncRNA_circRNA_eQTL@532bb9334753e4c753ca92c5d8afb34ec6215a97");
        warnings.add("Confirm pre-alignment, ancestry and the input windows. Freq from the QTL is used for both traits. "
                + "The scripts ignore freq2 and replace minorAF. SNP names label the leads only.");
        warnings.add("The study did not specify the coloc version. Comparison uses 5.1.0. "
                + "Unmodified scripts fail with 5.2.3 because they omit SNP identifiers.");
        if (total==0) warnings.add("N2 carryover. The first probe uses each row's N2 to standardize GWAS effects. "
                + "Its first N2 is used for SD estimation and all later probes. Check input order or supply a fixed --gwas-n.");
        var probes = read(pin.path());
        manifest.put("probes",probes.size());
        int hits=0;
        try (var table = output(dir,"results.tsv","Probe","Probe_Chr","Probe_bp","eGene_topSNP","eGene_topSNP_p",
                        "GWAS_topSNP","GWAS_topSNP_p","nsnps","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf");
             var audit = output(dir,"probes.tsv","probe_id","gene","first_row","qtl_n","gwas_n","mode","qtl_sd",
                        "gwas_sd","article_pp4_gt_0.8","table_pp4_ge_0.8");
             var effects = output(dir,"variants.tsv","probe_id","input_row","snp","maf","gwas_n","varbeta_qtl",
                        "z_qtl","log_abf_qtl","varbeta_gwas","z_gwas","log_abf_gwas","snp_pp_h4")) {
            for (var entry : probes.entrySet()) {
                String key = entry.getKey();
                Probe probe = entry.getValue();
                List<Row> rows = probe.rows();
                boolean perRow = total==0;
                if (perRow) total = size(rows.get(0));
                var pairs = new ArrayList<BrainProbeColoc.Pair>(rows.size());
                var names = new HashSet<String>();
                Row q = rows.get(0), g = q;
                int tq=0, tg=0;
                for (Row r : rows) {
                    if (r.p()<q.p()) { q=r; tq=0; }
                    if (r.p2()<g.p2()) { g=r; tg=0; }
                    if (r.p()==q.p()) tq++;
                    if (r.p2()==g.p2()) tg++;
                    names.add(r.snp());
                    pairs.add(new BrainProbeColoc.Pair(r.f(),r.b(),r.se(),r.b2(),r.se2(),perRow ? size(r) : total));
                }
                if (names.size()!=rows.size()) warnings.add(key + " has repeated SNP labels. Each row contributes independently. "
                        + "Check for duplicate statistics before interpretation.");
                if (tq>1 || tg>1) warnings.add(key + " has tied minimum P values. The first row wins each tie.");
                if (q.p()==0 || g.p2()==0) warnings.add(key + " has zero lead P. Check reporting precision.");
                BrainProbeColoc.Result result;
                try { result = BrainProbeColoc.analyze(pairs,qtlN,total,cc); }
                catch (IllegalArgumentException ex) { throw new IOException("Check probe " + key + ". " + ex.getMessage(),ex); }
                for (String w : result.warnings()) warnings.add(key + " " + w);
                if (result.articlePass()) hits++;
                // The authors label their first column Probe but fill it with the gene.
                table.printRecord(probe.gene(),probe.chr(),probe.bp(),q.snp(),q.p(),g.snp(),g.p2(),rows.size(),
                        result.h0(),result.h1(),result.h2(),result.h3(),result.h4());
                audit.printRecord(key,probe.gene(),rows.get(0).line(),qtlN,total,cc ? "RAW" : perRow ? "ROW_N2" : "FIXED",
                        result.qtlSd(),cc ? "NA" : result.gwasSd(),result.articlePass(),result.tablePass());
                for (int i=0; i<rows.size(); i++) {
                    var v = result.variants().get(i);
                    Row r = rows.get(i);
                    effects.printRecord(key,r.line(),r.snp(),Math.min(r.f(),1-r.f()),pairs.get(i).gwasN(),
                            v.variance1(),v.z1(),v.logAbf1(),v.variance2(),v.z2(),v.logAbf2(),v.sourceConditionalSharedPosterior());
                }
            }
        }
        manifest.put("pp4_gt_0.8",hits);
    }

    private static double size(Row r) throws IOException {
        double n = number(r.n2(),"N2 at row " + r.line());
        if (n<=0) throw new IOException("N2 must be positive at row " + r.line());
        return n;
    }

    private static Map<String,Probe> read(Path path) throws IOException {
        var probes = new LinkedHashMap<String,Probe>();
        try (var table = open(path,COLUMNS)) {
            if (!table.getHeaderNames().equals(List.of(COLUMNS)))
                throw new IOException("Use the exact 20 ordered column names in brain-coloc.md");
            for (var row : table) {
                long line = row.getRecordNumber()+1;
                String id = label(row,"Probe"), gene = label(row,"Gene");
                String chr = label(row,"Probe_Chr"), bp = label(row,"Probe_bp");
                var probe = probes.computeIfAbsent(id,k -> new Probe(gene,chr,bp,new ArrayList<>()));
                if (!probe.gene().equals(gene) || !probe.chr().equals(chr) || !probe.bp().equals(bp))
                    throw new IOException("Inconsistent gene or position for probe " + id + " at row " + line);
                double f = value(row,"Freq"), se = value(row,"se"), se2 = value(row,"se2");
                double p = value(row,"p"), p2 = value(row,"p2");
                if (f<=0 || f>=1 || se<=0 || se2<=0 || p<0 || p>1 || p2<0 || p2>1)
                    throw new IOException("Check Freq, SEs and P values at row " + line);
                probe.rows().add(new Row(line,label(row,"SNP"),f,value(row,"b"),se,p,value(row,"beta2"),se2,p2,row.get("N2")));
            }
        }
        if (probes.isEmpty()) throw new IOException("No paired QTL/GWAS rows");
        return probes;
    }

    private static String label(CSVRecord row,String name) throws IOException {
        String s = field(row,name);
        if (s.equals("NA") || s.chars().anyMatch(Character::isWhitespace))
            throw new IOException("Check " + name + " at row " + (row.getRecordNumber()+1));
        return s;
    }

    private static double value(CSVRecord row,String name) throws IOException {
        return number(field(row,name),name + " at row " + (row.getRecordNumber()+1));
    }
}
