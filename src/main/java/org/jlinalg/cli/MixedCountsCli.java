/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import com.google.gson.Gson;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Explicit, local glmmTMB models and paired probability comparisons. */
final class MixedCountsCli {
    private MixedCountsCli() {}
    private static final String HELP="""
            mixed-counts fit --input table.tsv --response Y --family compois|beta|nbinom1|nbinom2
              --terms A,B,A:B,x [--factors A,B] [--random subject,site] [--offset logExposure]
              [--test A:B] [--report full|reduced] [--coding treatment|sum]
              [--emmeans A,B] [--stratify true|false] [--pool true|false]
              [--adjust tukey|sidak|bonferroni|holm|none]
              [--diagnostics true|false] [--nsim 250] [--seed 123] [--simulate conditional|unconditional]
              [--rscript Rscript] [--timeout 900] --out NEW
              Supply a unique id per row. Use complete observations. Mark categorical terms explicitly.
              Requires R with glmmTMB and jsonlite. Margins require emmeans and diagnostics require DHARMa.
            mixed-counts correlate --input pairs.tsv --out NEW
              Java Pearson correlation of supplied id, reference_p, alternative_p and optional stratum.
            Read WARNINGS.md. SKIP3 means restore an input or install the named dependency if permitted.
            FAIL2 means check inputs, options and fit diagnostics. Retry in a new output directory.
            See docs/literature/mixed-counts.md.
            """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var keys=switch (mode) {
                case "fit" -> Set.of("input","out","family","terms","factors","random","response","offset","test",
                        "coding","report","emmeans","stratify","pool","adjust","diagnostics","nsim","seed","simulate",
                        "rscript","timeout");
                case "correlate" -> Set.of("input","out");
                default -> throw new IllegalArgumentException("Choose fit or correlate");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("mixed-counts",mode,opts,out,err,(dir,meta,warnings)->{
                Pin pin=input(opts,"input");
                meta.put("input_sha256",pin.sha256());
                if (mode.equals("fit")) fit(pin.path(),dir,opts,meta,warnings);
                else PairedModelTests.correlate(pin.path(),dir,meta,warnings);
                pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See mixed-counts --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts,String key,String... choices) throws IOException {
        String v=opts.getOrDefault(key,choices[0]);
        if (!List.of(choices).contains(v)) throw new IOException("Choose --"+key+" from "+String.join(", ",choices));
        return v;
    }

    private static boolean enabled(Map<String,String> opts,String key) throws IOException {
        return choice(opts,key,"false","true").equals("true");
    }

    static Map<String,Object> controls(Map<String,Object> design,Map<String,String> opts) throws IOException {
        var cfg=new LinkedHashMap<>(design);
        var drop=(List<?>)design.get("test");
        String report=choice(opts,"report","full","reduced");
        if (report.equals("reduced") && drop.isEmpty()) throw new IOException("Use --test before --report reduced");
        cfg.put("report",report);
        cfg.put("coding",choice(opts,"coding","treatment","sum"));
        var names=opts.containsKey("emmeans") ? List.of(opts.get("emmeans").split(",",-1)) : List.<String>of();
        if (!((List<?>)design.get("factors")).containsAll(names) || new HashSet<>(names).size()!=names.size())
            throw new IOException("Choose distinct --emmeans names from --factors");
        if (report.equals("reduced") && !Collections.disjoint(names,drop))
            throw new IOException("The selected model omits a requested --emmeans term");
        if (names.isEmpty() && !Collections.disjoint(opts.keySet(),Set.of("adjust","stratify","pool")))
            throw new IOException("Supply --emmeans before choosing comparison options");
        boolean stratify=enabled(opts,"stratify"),pool=enabled(opts,"pool");
        String adjust=choice(opts,"adjust","tukey","sidak","bonferroni","holm","none");
        if (stratify && names.size()!=2) throw new IOException("Choose two factors for --stratify true");
        if (pool && (!stratify || adjust.equals("tukey")))
            throw new IOException("Pooled comparisons require stratification and an adjustment suitable for multiple sets of pairs");
        cfg.put("emmeans",names);
        cfg.put("stratify",stratify);
        cfg.put("pool",pool);
        cfg.put("adjust",adjust);
        boolean diagnostics=enabled(opts,"diagnostics");
        if (!diagnostics && !Collections.disjoint(opts.keySet(),Set.of("nsim","seed","simulate")))
            throw new IOException("Specify --diagnostics true to request simulation options");
        cfg.put("diagnostics",diagnostics);
        cfg.put("simulate",choice(opts,"simulate","conditional","unconditional"));
        cfg.put("nsim",FollowupSupport.integer(opts,"nsim",250,20,100000));
        cfg.put("seed",FollowupSupport.integer(opts,"seed",123,1,Integer.MAX_VALUE));
        return cfg;
    }

    private static void fit(Path input,Path dir,Map<String,String> opts,Map<String,Object> meta,
                            List<String> warnings) throws Exception {
        Path scratch=Files.createDirectory(dir.resolve("run"));
        Path selected=scratch.resolve("selected.tsv"),log=scratch.resolve("worker.log");
        Map<String,Object> cfg=controls(MixedCountsDesign.prepare(input,selected,opts),opts);
        meta.put("model",cfg);
        meta.put("selected_sha256",FollowupSupport.hash(selected));
        Files.writeString(scratch.resolve("request.json"),new Gson().toJson(cfg));
        Path script=scratch.resolve("fit.R");
        try (var resource=MixedCountsCli.class.getResourceAsStream("/org/jlinalg/mixed-counts/fit.R")) {
            if (resource==null) throw new IOException("Restore the complete OmicsMatic JAR with the mixed-counts R worker");
            Files.copy(resource,script);
        }
        meta.put("worker_sha256",FollowupSupport.hash(script));
        String rscript=opts.getOrDefault("rscript","Rscript");
        if (rscript.contains("/") || rscript.contains("\\")) rscript=Path.of(rscript).toAbsolutePath().toString();
        int timeout=FollowupSupport.integer(opts,"timeout",900,1,Integer.MAX_VALUE);
        int code=process(List.of(rscript,"--vanilla","fit.R"),log,scratch,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log));
        if (code!=0) throw new IOException("R model failure (exit "+code+"). "+diagnostic(log));
        try {
            if (!FollowupSupport.hash(selected).equals(meta.get("selected_sha256")))
                throw new IOException("Staged data changed during fitting");
            MixedCountsResult.accept(scratch,dir,cfg,warnings);
            if (Files.size(log)>0) {
                try (var reader=new BufferedReader(new InputStreamReader(Files.newInputStream(log),
                        java.nio.charset.StandardCharsets.UTF_8))) {
                    int count=0;
                    for (String line; (line=reader.readLine())!=null;) {
                        if (line.isBlank()) continue;
                        if (++count>24) {
                            warnings.add("R produced further messages. Check the R installation and package versions.");
                            break;
                        }
                        warnings.add("R startup or package output. "+line.substring(0,Math.min(line.length(),500)));
                    }
                }
            }
        } catch (NoSuchFileException e) {
            throw new IOException("Missing worker output. Verify the selected Rscript and package installation",e);
        }
        FollowupSupport.removeTree(scratch);
    }
}
