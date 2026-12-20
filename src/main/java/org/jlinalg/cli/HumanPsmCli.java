/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Count assignments in existing P032 interact reports with two concordant SDRFs. */
public final class HumanPsmCli {
    private HumanPsmCli() {}
    private static final String HELP="""
            human-psm count --reports DIR --design SDRF --check-design SDRF --out NEW
              [--min-probability P] [--published COUNTS.tsv]
              Supply both original P032 designs and their 12 interact-lu*.pep.xml reports (plain or gzipped).
              P is an inclusive threshold from 0 through 1. Default 0.
              Compare primary, unique and inclusive assignments with optional published triplets.
            human-psm qvalue --reports DIR --design SDRF --check-design SDRF --out NEW
              --score probability|hyperscore|expect --scope pooled|run
              --correction none|plus-one --max-q Q [--published COUNTS.tsv]
              Estimate PSM q-values within observed reports. Q is inclusive from 0 through 1.
              Review curve.tsv and pools.tsv. One-sided populations have no q-values.
            WARNING. Search skipped. No MaxQuant, MSFragger, protein FDR, interaction scoring or LFQ.
            SKIP3. Restore missing inputs or skip. FAIL2. Check data, options and destination.
            NO_RESULT. No retained spectra. See WARNINGS.md and docs/literature/human-psm.md.
            """;

    public static int run(String[] args) { return run(args,System.out,System.err); }

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args.length<=2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        List<String> warnings=new ArrayList<>();
        int[] exit={0};
        try {
            String mode=args[0];
            boolean estimate=mode.equals("qvalue");
            if (!estimate && !mode.equals("count")) throw new IllegalArgumentException("Choose count or qvalue");
            var options=options(Arrays.copyOfRange(args,1,args.length),
                    estimate ? Set.of("reports","design","check-design","published","score","scope","correction","max-q","out")
                             : Set.of("reports","design","check-design","published","min-probability","out"));
            var inputs=List.of("design","check-design","published");
            for (String key:List.of("reports","design","check-design","out")) required(options,key);
            String threshold=estimate ? required(options,"max-q") : options.getOrDefault("min-probability","0");
            String invalid=estimate ? "Supply --max-q from 0 through 1" : "Supply a probability from 0 through 1";
            if (!threshold.matches("(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[eE][+-]?[0-9]+)?"))
                throw new IllegalArgumentException(invalid);
            double cutoff=Double.parseDouble(threshold);
            if (!Double.isFinite(cutoff) || cutoff>1 || new java.math.BigDecimal(threshold).compareTo(java.math.BigDecimal.ONE)>0
                    || (cutoff==0 && new java.math.BigDecimal(threshold).signum()!=0))
                throw new IllegalArgumentException(invalid);
            var profile=estimate ? new HumanPsmQvalue(options,cutoff) : null;
            transaction(options,"human-psm "+mode,(root,manifest)->{
                manifest.put("options",options);
                manifest.put(estimate?"max_q":"min_probability",cutoff);
                warnings.add("WARNING. Search skipped. No MaxQuant or MSFragger execution. "
                        +"P032 reports MaxQuant, while the deposited interact files carry MSFragger metadata. "
                        +"Check provenance.tsv before interpreting the counts.");
                if (estimate) {
                    warnings.add("WARNING. Conditional PSM estimates for observed reports only. Check the complete "+
                            "competition, score calibration, prefiltering and equal target/decoy search space before use. "+
                            "No peptide, protein or interaction FDR is inferred. Do not substitute these values for SAINTexpress BFDR.");
                    warnings.add("Both score directions include exact ties. Inspect curve.tsv and pools.tsv. "+
                            "Uncapped ratios above one are possible. See docs/literature/human-psm-qvalue.md.");
                } else warnings.add("WARNING. The peptideprophet_result cutoff is a sensitivity check only. "
                        +"Check analysis summaries for Percolator. No FDR, interaction scores or LFQ estimated.");
                var stage=Files.createDirectory(root.resolve("run"));
                String status;
                try {
                    Map<String,Path> files=new TreeMap<>();
                    Map<String,String> hashes=new TreeMap<>();
                    for (String name:inputs) {
                        if (!options.containsKey(name)) continue;
                        Path path=Path.of(FollowupSupport.required(options,name));
                        if (!Files.isRegularFile(path) || !Files.isReadable(path))
                            throw new NoSuchFileException("Supply readable --"+name);
                        hashes.put(name,FollowupSupport.hash(path));
                        files.put(name,path);
                    }
                    manifest.put("input_sha256",hashes);
                    var layout=HumanPsmDesign.verify(files.get("design"),files.get("check-design"));
                    Path dir=Path.of(options.get("reports"));
                    for (var names:layout.values()) for (String run:names) {
                        Path path=HumanPsmDesign.report(dir,run);
                        if (!Files.isRegularFile(path) || !Files.isReadable(path))
                            throw new NoSuchFileException("Supply readable interact report for "+run);
                        files.put(run,path);
                        hashes.put(run,FollowupSupport.hash(path));
                    }
                    var metrics=HumanPsmCounts.run(files,layout,stage,cutoff,profile,warnings);
                    manifest.put("totals",metrics);
                    try (var writer=Files.newBufferedWriter(stage.resolve("summary.tsv"))) {
                        writer.write("metric\tvalue\n");
                        for (var entry:metrics.entrySet()) writer.write(entry.getKey()+"\t"+entry.getValue()+"\n");
                    }
                    for (String name:files.keySet())
                        if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                            throw new IOException("Input changed while reading --"+name);
                    status=metrics.get("output_rows")==0?"NO_RESULT":"completed";
                    if (metrics.get("output_rows")==0) warnings.add(0,estimate ?
                            "NO_RESULT. No accepted targets. Inspect the score, decoy counts, pools and q-value threshold." :
                            "NO_RESULT. No retained spectra. Check the reports and probability threshold.");
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    exit[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore the required files or skip. ":"FAIL2. Check reports, designs and options. ")+
                            message(ex)+". See human-psm --help and retry in a fresh directory.");
                }
                if (exit[0]==0) {
                    try (var files=Files.list(stage)) {
                        for (Path p:files.toList()) Files.move(p,root.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(stage);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# human-psm "+mode+" — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return exit[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See human-psm --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
