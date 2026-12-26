/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** R047 Supplementary Note 3, Sanger main phase and separate deCODE report review. Local decisions from measured metrics. */
public final class SevenBridgesQcCli {
    private SevenBridgesQcCli() {}
    static final String INPUT =
            "sample\tfreemix\tdouble_error_fraction\tcoverage_15x\tproper_pairs\tmin_length\tnrd";
    private static final String HELP = """
            seven-bridges-qc --input metrics.tsv --out NEW
            seven-bridges-qc sanger --reports samples.tsv --out NEW
            Use the exact tab-separated header
            """ + SangerReports.HEADER + """


            Use report paths relative to this TSV. selfsm must identify the same sample with RG ALL.
            For read_haps supply one summary per sample or a dash for missing. Review all assignments.
            Exact counts decide the double error test. Inspect contamination.tsv and WARNINGS.md.
            Reuse metrics.tsv with nrd --metrics when all NRD values are dashes.
            seven-bridges-qc nrd --input reports.tsv --out NEW [--metrics metrics.tsv]
            The nrd mode combines bcftools 1.9 stats reports for the R047 parse_bcftools_stats task.
            Give a TSV with columns chromosome and report. Paths are relative to this TSV.
            Use distinct, complete chromosomes for each sample, in a consistent file order.
            Read samples.tsv, chromosomes.tsv and concordance.tsv. Zero informative calls yield
            missing NRD. For main-phase array SNP comparisons only, add --metrics with nrd
            set to a dash for everyone and supply reports for exactly the PROCEED samples.
            Local R047 Sanger main-phase decisions only. No network access or task submission.
            Supply a UTF-8 TSV with this header and one row per sample
            """ + INPUT + """


            Use fractions from 0 through 1, not percentages. min_length is in bp.
            Give double_error_fraction as a decimal or exact double_errors/pairs.
            coverage_15x, proper_pairs and nrd also accept integer numerator/denominator.
            Use covered/eligible bases, proper/mapped pairs and discordant/informative calls.
            A dash means missing for double_error_fraction and nrd only.
            At 0.01 <= freemix < 0.05 the main phase requires double_error_fraction < 0.002.
            Pass coverage_15x >= 0.95, proper_pairs > 0.95 and min_length > 100.
            Phase 3 requires nrd < 0.02. Supply a dash for nrd before phase 3.
            Read decisions.tsv, WARNINGS.md and analysis-status.json. A completed run
            can contain failed QC, missing measurements or samples needing more sequencing.
            SKIP3. Restore a readable input. FAIL2. Correct data and use a new output folder.
            Keep sample files private. Use --no-log --no-config for a standalone check.
            """ + DecodeQc.HELP;

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if ("sanger".equals(args[0]))
                return SangerReports.run(Arrays.copyOfRange(args,1,args.length),out,err);
            if ("decode".equals(args[0]))
                return DecodeQc.run(Arrays.copyOfRange(args,1,args.length),out,err);
            if ("nrd".equals(args[0]))
                return SevenBridgesNrd.run(Arrays.copyOfRange(args,1,args.length),out,err);
            var opts=options(args,Set.of("input","out"));
            int[] exit={0};
            var warnings=new ArrayList<String>();
            transaction(opts,"seven-bridges-qc",(dir,manifest)-> {
                manifest.put("study","R047");
                manifest.put("method","Supplementary Note 3, main phase, local QC only");
                String status;
                try {
                    String path=opts.get("input");
                    if (path==null || path.isBlank() || !Files.isRegularFile(Path.of(path)) || !Files.isReadable(Path.of(path)))
                        throw new NoSuchFileException("Restore a readable metrics TSV and supply --input");
                    Path input=Path.of(path);
                    long total=analyze(input,dir,warnings,null);
                    if (!(manifest.get("input_sha256") instanceof Map<?,?> inputs) || !hash(input).equals(inputs.get("input")))
                        throw new IOException("Input changed during analysis. Supply a stable TSV");
                    manifest.put("samples",total);
                    status=total==0?"no_result":"completed";
                } catch (Exception e) {
                    Files.deleteIfExists(dir.resolve("decisions.tsv"));
                    Files.deleteIfExists(dir.resolve("summary.tsv"));
                    boolean skip=e instanceof NoSuchFileException || e instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.clear();
                    warnings.add((skip?"SKIP3. ANALYSIS SKIPPED. ":"FAIL2. ANALYSIS FAILED. ")
                            +Objects.toString(e.getMessage(),e.getClass().getSimpleName())
                            +". Check seven-bridges-qc --help and retry in a new directory.");
                }
                manifest.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# R047 sample QC — "+status+"\n\n"
                        +String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+opts.get("out"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. ANALYSIS FAILED. "+e.getMessage()+". Check seven-bridges-qc --help and choose a new directory.");
            return 2;
        }
    }

    static long analyze(Path input,Path dir,List<String> warnings,Map<String,String> snpCalls) throws IOException {
        // When combining reports, consume exactly the samples eligible for phase 3.
        var remaining=snpCalls==null?null:new HashMap<>(snpCalls);
        var seen=new HashSet<String>();
        var phase=new HashMap<String,Long>();
        var identity=new HashMap<String,Long>();
        try (var in=Files.newBufferedReader(input); var w=Files.newBufferedWriter(dir.resolve("decisions.tsv"))) {
            if (!INPUT.equals(in.readLine())) throw new IOException("Expected tab-separated header "+INPUT);
            row(w,"sample contamination coverage pairs length phase2 identity".split(" "));
            long line=1;
            for (String text;(text=in.readLine())!=null;) {
                line++;
                String[] v=text.split("\t",-1);
                if (v.length!=7) throw new IOException("Line "+line+" requires seven tab-separated fields");
                if (!v[0].matches("[A-Za-z0-9_][A-Za-z0-9_.:-]{0,255}") || !seen.add(v[0]))
                    throw new IOException("Line "+line+" needs a unique sample ID. Use letters, digits or underscore first, then letters, digits, underscore, dot, colon or hyphen");
                SevenBridgesQc.Result r;
                try {
                    r=SevenBridgesQc.evaluate(v[1],v[2],v[3],v[4],v[5],v[6]);
                } catch (IOException bad) {
                    throw new IOException("Line "+line+". "+bad.getMessage());
                }
                String call=r.identity();
                if (remaining!=null) {
                    if (!"-".equals(v[6])) throw new IOException("Line "+line+" must leave nrd as a dash with --metrics");
                    if ("PROCEED".equals(r.phase2())) {
                        call=remaining.remove(v[0]);
                        if (call==null) throw new IOException("Missing SNP report for eligible metrics row "+line);
                    }
                }
                phase.merge(r.phase2(),1L,Long::sum);
                identity.merge(call,1L,Long::sum);
                row(w,new String[]{v[0],r.contamination(),r.coverage(),r.pairs(),r.length(),r.phase2(),call});
            }
        }
        if (remaining!=null && !remaining.isEmpty())
            throw new IOException("Unexpected report samples. Supply only PROCEED samples from --metrics");
        long topup=phase.getOrDefault("TOP_UP",0L), hold=phase.getOrDefault("HOLD",0L);
        long fail=phase.getOrDefault("FAIL",0L), proceed=phase.getOrDefault("PROCEED",0L);
        long missing=identity.getOrDefault("MISSING",0L), mismatch=identity.getOrDefault("FAIL",0L);
        try (var w=Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            row(w,"samples proceed top_up hold phase2_fail identity_pass identity_fail identity_missing".split(" "));
            row(w,new String[]{""+seen.size(),""+proceed,""+topup,""+hold,""+fail,
                    ""+identity.getOrDefault("PASS",0L),""+mismatch,""+missing});
        }
        if (seen.isEmpty()) warnings.add("NO_RESULT. Supply one row per sample after the header.");
        if (hold>0) warnings.add("HOLD ("+hold+"). Supply the required read_haps double error fraction.");
        if (topup>0) warnings.add("TOP_UP ("+topup+"). Only coverage failed. Recompute QC from the merged alignments after additional sequencing.");
        if (fail>0) warnings.add("Phase 2 FAIL ("+fail+"). Review the failed columns in decisions.tsv before proceeding.");
        if (missing>0) warnings.add("MISSING ("+missing+"). Phase 2 passed. Supply an NRD measurement before accepting identity.");
        if (mismatch>0) warnings.add("Identity FAIL ("+mismatch+"). Check sample matching and array genotype concordance.");
        warnings.add("R047 main phase uses fractions. The overview requires the double error check at exactly 0.01 FREEMIX. The later phase 3 description says above 0.01. Confirm the intended protocol.");
        warnings.add("Check input metrics and sample labels. This local decision table does not run hosted workflows. Keep files private.");
        return seen.size();
    }
}
