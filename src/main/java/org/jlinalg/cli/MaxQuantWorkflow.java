/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.MaxQuantRelocation.*;

final class MaxQuantWorkflow {
    private MaxQuantWorkflow() {}
    static final String HELP="""

        reporter-quant mqpar --mqpar mqpar.xml --out NEW [--action inspect|prepare|dry-run|run]
          inspect (default)   Optionally check --parameters parameters.txt and --summary summary.txt
          prepare             --raw-dir DIR --fasta-dir DIR [--library-dir DIR]
          dry-run or run      As prepare, plus --program MaxQuantCmd.dll|MaxQuantCmd.exe
                              [--runner dotnet|mono|PATH] [--timeout SECONDS]
        For MaxDIA use --library-dir DIR with group-0/library-1, group-0/library-2, etc.
        The native inspect and prepare operations never start external software.
        WARNING. Licensed dry-run and run are pending real-runtime validation. Supply your own license.
        SKIP3 restore missing prerequisites. FAIL2 check design, outputs and runtime and use a fresh directory.
        See docs/literature/maxquant-workflows.md. Keep the entire output directory private.
        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 && Set.of("--help","-h").contains(args[0])) {out.print(HELP); return 0;}
        try {
            var options=FollowupSupport.options(args,Set.of("action","mqpar","out","parameters","summary",
                    "raw-dir","fasta-dir","library-dir","program","runner","timeout"));
            return VariantScoreAnalysis.execute("reporter-quant","mqpar",options,out,err,
                    (dir,m,w)->analyze(options,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". Check reporter-quant mqpar --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> options,Path dir, Map<String,Object> m,List<String> warnings)
            throws Exception {
        String action=options.getOrDefault("action","inspect");
        boolean inspect=action.equals("inspect"), dry=action.equals("dry-run"), execute=dry || action.equals("run");
        if (!inspect && !execute && !action.equals("prepare"))
            throw new IOException("Choose inspect, prepare, dry-run or run");
        if (!execute && !Collections.disjoint(options.keySet(),Set.of("program","runner","timeout")))
            throw new IOException("Runtime options require an explicit --action dry-run or run");
        if (inspect && !Collections.disjoint(options.keySet(),Set.of("raw-dir","fasta-dir","library-dir")))
            throw new IOException("Use --action prepare to relocate a design");
        if (!inspect && (options.containsKey("parameters") || options.containsKey("summary")))
            throw new IOException("Check existing exports separately with --action inspect");
        var xml=input(options,"mqpar");
        var d=MaxQuantDesign.read(xml.path());
        var files=inputs(d);
        m.put("action",action);
        m.put("mqpar_sha256",xml.sha256());
        m.put("maxquant_version",d.version());
        m.put("raw_count",d.runs().size());
        m.put("fasta_count",d.fasta().size());
        m.put("group_count",d.groups().size());
        m.put("threads",d.threads());
        m.put("vendor_step","skipped");
        describe(dir,d,files,warnings);
        if (!execute) warnings.add("OFFLINE. Licensed MaxQuant and MaxDIA execution skipped. "+
                "This checks the design only. Use your own licensed installation for a search.");
        if (inspect) {
            var parameters=options.containsKey("parameters")?input(options,"parameters"):null;
            var summary=options.containsKey("summary")?input(options,"summary"):null;
            MaxQuantExports.compare(d,parameters==null?null:parameters.path(),summary==null?null:summary.path(),dir,m,warnings);
            if (parameters!=null) {parameters.check(); m.put("parameters_sha256",parameters.sha256());}
            if (summary!=null) {summary.check(); m.put("summary_sha256",summary.sha256());}
            if (parameters==null && summary==null) warnings.add("Supply --parameters and --summary to compare existing exports.");
        } else {
            int timeout=FollowupSupport.integer(options,"timeout",86400,1,2592000);
            if (execute) warnings.add("EXPERIMENTAL. Real licensed execution remains unvalidated. "+
                    "Check the vendor version, job list, free space and result files independently.");
            var prefix=execute?MaxQuantRuntime.probe(options,d,dir,m):List.<String>of();
            var plan=new Plan(files,options);
            Path scratch=execute?Files.createDirectory(dir.resolve("job")):null;
            plan.prepare(d,dir,scratch);
            plan.check();
            if (execute) {
                MaxQuantRuntime.execute(prefix,dry,timeout,d,dir,scratch,m,warnings);
                FollowupSupport.removeTree(scratch);
                plan.check();
            }
            m.put("prepared_xml_sha256",FollowupSupport.hash(dir.resolve("mqpar.xml")));
            warnings.add("The relocated mqpar.xml contains private paths. Confirm the local input identities "+
                    "against inputs.tsv before reuse. Run jobs in a fresh directory.");
        }
        xml.check();
    }

    private static void describe(Path dir,MaxQuantDesign d,List<Input> files,List<String> warnings) throws IOException {
        try (var t=Files.newBufferedWriter(dir.resolve("runs.tsv"))) {
            t.write("raw_file\texperiment\tfraction\tparameter_group\tptm\treference_channel\n");
            for (var r:d.runs()) t.write(r.file()+"\t"+r.experiment()+"\t"+r.fraction()+"\t"+r.group()+"\t"
                    +r.ptm()+"\t"+r.reference()+"\n");
        }
        try (var t=Files.newBufferedWriter(dir.resolve("groups.tsv"))) {
            t.write("group\trun_type\tlfq_mode\tlfq_min_ratios\tmultiplicity\tchannels\tenzymes\tvariable_mods\tfixed_mods\n");
            int i=0;
            for (var g:d.groups()) t.write(i++ +"\t"+g.type()+"\t"+g.lfq()+"\t"+g.minRatios()+"\t"+g.multiplicity()
                    +"\t"+g.channels()+"\t"+g.enzymes()+"\t"+g.variableMods()+"\t"+g.fixedMods()+"\n");
        }
        try (var t=Files.newBufferedWriter(dir.resolve("settings.tsv"))) {
            t.write("key\tvalue\nmaxQuantVersion\t"+d.version()+"\nnumThreads\t"+d.threads()+"\n");
            for (var e:new TreeMap<>(d.settings()).entrySet()) t.write(e.getKey()+"\t"+e.getValue()+"\n");
        }
        try (var t=Files.newBufferedWriter(dir.resolve("files.tsv"))) {
            t.write("role\tsubdirectory\tfilename\n");
            for (var f:files) t.write(f.role()+"\t"+f.directory()+"\t"+f.file()+"\n");
        }
        if (d.runs().stream().anyMatch(r->r.fraction()==32767))
            warnings.add("32767 denotes an unset fraction. Preserve it and check missing experiment labels before grouping.");
        if (d.groups().stream().anyMatch(g->g.type().toLowerCase(Locale.ROOT).contains("maxdia")))
            warnings.add("MaxDIA design. Verify library order, version and sample provenance. DDA library generation remains separate.");
        if (Boolean.parseBoolean(d.settings().get("ibaq")))
            warnings.add("iBAQ enabled. Check charge handling and peptide ownership against exported measurements before reconstruction.");
    }
}
