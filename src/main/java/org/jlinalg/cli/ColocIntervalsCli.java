/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.ColocIntervals.*;
import static org.jlinalg.cli.ColocPriorMath.*;
import static org.jlinalg.cli.ColocIntervalInput.Entry;

/** Locate and audit each run of shared-variant priors that satisfies a decision rule. */
final class ColocIntervalsCli {
    private ColocIntervalsCli() {}
    static final String HELP="""

        coloc-signals intervals --summary FILE --out NEW --rule "H4 > 0.8 & H4/H3 > 5" [--points 100]
          Use the same five-posterior inputs and effective priors as coloc-signals sensitivity.
        coloc-signals intervals --format p201 --summary FileS1_COLOC.zip --out NEW
          Accept the original P201 inner archive or one original *_coloc_res_sensitivity.tsv[.gz].
          Apply the fixed P201 rule and 100 points. Review each range in intervals.tsv.
          WARNINGS.md flags missing comparisons, rejected grids and invalid probabilities.
          See decisions.tsv for the script default and a separate paper-prior scenario.
          SKIP3 restore the input. FAIL2 check the summary and rule. Retry in a fresh directory.
          See docs/literature/coloc-intervals.md.
        """;
    private static final String RULE="H4 > 0.8 & H4/H3 > 5";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 && Set.of("--help","-h").contains(args[0])) {out.print(HELP); return 0;}
        try {
            var opts=FollowupSupport.options(args,Set.of("summary","format","out","rule","points","p1","p2","p12"));
            return VariantScoreAnalysis.execute("coloc-signals","intervals",opts,out,err,
                    (dir,m,w)->analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". Check coloc-signals intervals --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w)
            throws IOException {
        String format=opts.getOrDefault("format","summary");
        boolean study=format.equals("p201");
        if (!study && !format.equals("summary")) throw new IOException("Choose --format summary or p201");
        if (study && !Collections.disjoint(opts.keySet(),Set.of("rule","points","p1","p2","p12")))
            throw new IOException("P201 uses a fixed rule, grid and effective priors. Omit overrides");
        int steps=FollowupSupport.integer(opts,"points",100,2,10000);
        String expression=study ? RULE : FollowupSupport.required(opts,"rule");
        var rule=ColocPriorRule.parse(expression);
        var file=AnalysisFileSupport.input(opts,"summary");
        List<Entry> items=study ? ColocIntervalInput.read(file.path()) :
                ColocPriorInput.read(file.path(),opts).stream()
                        .map(r->new Entry("NA",r.id(),r,"NA",null,null)).toList();
        if ((long)items.size()*steps>10_000_000) throw new IOException("Split into batches of at most ten million points");
        m.put("summary_sha256",file.sha256());
        m.put("rule",expression);
        m.put("format",format);
        m.put("points",steps);
        m.put("comparisons",items.size());
        m.put("calculation","coloc 5.2.3 sensitivity with rounded grid endpoints");
        if (study) w.add("PRIOR DISCREPANCY. The authors' script uses the coloc.abf default p12 of 1e-5. "+
                "The paper describes 1e-6. Compare the recorded intervals and the separate reweighted scenario. "+
                "These are summary calculations. Confirm original priors and input variants before interpretation.");
        var totals=new Totals();
        Map<String,Totals> groups=new TreeMap<>();
        try (var decisions=Files.newBufferedWriter(dir.resolve("decisions.tsv"));
             var intervals=Files.newBufferedWriter(dir.resolve("intervals.tsv"))) {
            decisions.write("trait\tcomparison\tnsnps\tp1\tp2\tp12\th3\th4\th4_over_h3\tcall\tstatus\tadmission"
                    +"\tn_pass\truns\tlower\tupper\tinvalid_grid\tinvalid_points\treported_call\treported_lower"
                    +"\treported_upper\tcall_check\tbounds_check\tother_lower\tother_upper\tother_check"
                    +"\tpaper_h4\tpaper_h4_over_h3\tpaper_call\n");
            intervals.write("trait\tcomparison\trun\tfirst_index\tlast_index\tlower\tupper\tadmission\n");
            for (Entry item:items) try {
                write(item,study,steps,rule,decisions,intervals,totals,
                        groups.computeIfAbsent(item.trait(),k->new Totals()));
            } catch (IllegalArgumentException ex) {
                throw new IOException("Comparison "+item.trait()+" / "+item.gene()+". "+ex.getMessage(),ex);
            }
        }
        file.check();
        try (var summary=Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            summary.write("trait\trows\tbaseline_pass\tpassing_ids\twith_interval\tdisjoint\tno_shared\tsingle_variant"
                    +"\tgrid_rejected\tsource_only\tcall_differences\tbound_differences\tpaper_pass\n");
            for (var group:groups.entrySet()) group.getValue().write(summary,group.getKey(),study);
            totals.write(summary,"ALL",study);
        }
        totals.warn(w);
        m.put("baseline_pass",totals.pass);
        m.put("distinct_passing_ids",totals.ids.size());
        m.put("evaluated",totals.rows-totals.missing-totals.singleton-totals.rejected);
        m.put("source_only",totals.flagged);
        if (study) m.put("paper_scenario_pass",totals.alt);
    }

    private static String call(boolean pass) {return pass ? "PASS" : "FAIL";}
    private static String odds(double[] pp) {
        return pp[3]==0 ? (pp[4]==0 ? "NA" : "Inf") : Double.toString(pp[4]/pp[3]);
    }
    private static void line(BufferedWriter writer,Object... fields) throws IOException {
        for (int i=0;i<fields.length;i++) {
            if (i>0) writer.write("\t");
            writer.write(Objects.toString(fields[i],"NA"));
        }
        writer.write("\n");
    }

    private static void write(Entry e,boolean study,int steps,ColocPriorRule rule,BufferedWriter d,BufferedWriter runs,
                              Totals all, Totals trait) throws IOException {
        var row=e.row();
        var scan=scan(row,rule,steps);
        var ok=scan.evaluated();
        boolean present=row!=null;
        String decision=present ? call(rule.test(row.pp())) : "NA";
        var p=present ? row.original() : null;
        String observed=study && present ? (decision.equals(e.reported()) ? "MATCH" : "DIFFER") : "NA";
        String bounds=study ? match(scan,e) : "NA";
        Scan other=null;
        Point shifted=null;
        if (study && present) {
            var alternative=paper(row.n(),p);
            // Two distinct questions. Which assumed prior reproduces the published sensitivity
            // interval? What happens to the initial decision if we change the shared ABF factor?
            other=scan(new ColocPriorInput.Row(row.id(),row.n(),row.pp(),alternative,null),rule,steps);
            shifted=evaluate(row,alternative,false,rule);
        }
        boolean alt=shifted!=null && shifted.pass();
        line(d,e.trait(),e.gene(),present?row.n():null,present?p.p1():null,present?p.p2():null,present?p.p12():null,
                present?row.pp()[3]:null,present?row.pp()[4]:null,present?odds(row.pp()):null,
                decision,scan.status(),scan.admission(),ok?scan.passed():null,ok?scan.runs().size():null,
                scan.lower(),scan.upper(),ok?scan.invalidGrid():null,ok?scan.invalidPoints():null,
                e.reported(),e.lower(),e.upper(),observed,bounds,other==null?null:other.lower(),
                other==null?null:other.upper(),other==null?null:match(other,e),
                shifted==null?null:shifted.posterior()[4],shifted==null?null:odds(shifted.posterior()),
                shifted==null?null:call(alt));
        int index=0;
        for (Run run:scan.runs()) line(runs,e.trait(),e.gene(),++index,run.first(),run.last(),
                run.lower(),run.upper(),scan.admission());
        for (var total:List.of(all,trait)) {
            total.rows++;
            if (decision.equals("PASS")) {total.pass++; total.ids.add(e.gene());}
            if (index>0) total.has++;
            if (index>1) total.disjoint++;
            if (alt) total.alt++;
            if (observed.equals("DIFFER")) total.callDiff++;
            if (bounds.equals("DIFFER")) total.boundDiff++;
            if (scan.invalidPoints()>0) total.flagged++;
            switch (scan.status()) {
                case "NO_SHARED" -> total.missing++;
                case "SINGLE_VARIANT" -> total.singleton++;
                case "GRID_REJECTED" -> total.rejected++;
                case "EVALUATED" -> { }
                default -> throw new IllegalStateException(scan.status());
            }
        }
    }

    private static final class Totals {
        final Set<String> ids=new HashSet<>();
        int rows,pass,has,disjoint,missing,singleton,rejected,flagged,callDiff,boundDiff,alt;
        void write(BufferedWriter out,String name,boolean study) throws IOException {
            line(out,name,rows,pass,ids.size(),has,disjoint,missing,singleton,rejected,flagged,
                    study?callDiff:null,study?boundDiff:null,study?alt:null);
        }
        void warn(List<String> w) {
            if (missing>0) w.add("NO_SHARED. "+missing+" rows had no common variants. Check overlap. Leave decisions missing.");
            if (singleton>0) w.add("SINGLE_VARIANT. "+singleton+" rows have a zero H3 prior. "+
                    "Only the original decision is available. Recover more shared variants for sensitivity.");
            if (rejected>0) w.add("GRID_REJECTED. "+rejected+" grids have a rounded endpoint outside the source bounds. "+
                    "Review effective priors and runtime rounding. An unavailable interval is not a failed rule.");
            if (flagged>0) w.add("SOURCE_ONLY. "+flagged+" rows involve invalid probabilities. "+
                    "Withhold their ranges from inference. Review locus size and effective priors.");
            if (disjoint>0) w.add(disjoint+" comparisons have gaps between passing points. Read intervals.tsv for each run.");
            if (callDiff+boundDiff>0) w.add("DIFFER. "+callDiff+" decisions and "+boundDiff+" bounds differ from the "+
                    "reported values. Review original summaries, the prior and the rule before use.");
        }
    }
}
