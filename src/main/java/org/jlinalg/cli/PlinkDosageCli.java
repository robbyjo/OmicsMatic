/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Audited PLINK 2 operations on imputed panels, plus the independent P107 cohort screen. */
final class PlinkDosageCli {
    static final String HELP = """
        plink-tools --task dosage --operation glm|clump|ld|cohort-qc|score|score-combine --out NEW
        Java cohort-qc: --summary TSV --cases N --controls N
          Require ID BETA SE P MAF INFO. See qualified.tsv and cohort-qc.tsv.
        Java score-combine: --parts TSV --scope autosomes|subset --standardize sample|population|none
          [--pcs TSV] Adjust summed scores for supplied PCs before standardization.
          Supply CHR DIRECTORY for completed score operations. See docs/literature/plink-score.md.
        Java glm: add --engine native for VCF DS/GP or BGEN. Effects count ALT (omit-ref).
          No PLINK installation or runtime options. See docs/literature/plink-dosage-native.md.
        Java score: add --engine native for diploid VCF DS/GP or BGEN. Effects count A1.
          Mean imputation requires at least 50 samples treated as founders. See docs/literature/plink-score.md.
        Java ld: add --engine native for square r or r2 with VCF DS/GP or BGEN.
        Java clump: add --engine native --ld-mode unphased|haplotype.
          Both require a founder-only panel. Haplotype mode estimates LD from unphased input.
          For observed phase, supply a phase-aware panel to --engine plink2.
          See docs/literature/plink-dosage-ld.md for LD, clumping and member reports.
        Original PLINK 2 operations (default or --engine plink2) require --home SEALED_HOME
        or JLINALG_PLINK_HOME
        and one panel: --pfile PREFIX | --vcf VCF --dosage DS|GP |
                       --bgen BGEN --ref-mode ref-first|ref-last [--sample SAMPLE]
          glm: --cohort TSV --model linear|logistic|firth|firth-fallback
               --binary-coding none|0/1|1/2 --covariates none|NAME,... [--profile p107]
               Cohort columns FID IID TRAIT plus requested numeric covariates.
               For overlapping binary comparisons use --contrasts NAME,NAME,... --missing error|exclude
               with fid iid NAME NAME ... plus numeric covariates. A dot means outside a comparison.
               Standard profile only. Effects count ALT. See docs/literature/plink-contrasts.md.
          clump: --association TSV --ld-mode unphased|haplotype
               [--profile p107 | --clump-p1 0.0001 --clump-p2 0.01 --clump-r2 0.5 --clump-kb 250]
               ID A1 P plus INFO for P107. Use separate stratum and locus inputs.
          ld: [--stat r|r2 --allele-order ref|major --ld-mode unphased|haplotype]
               Square float64 LD with .vars order. Default unphased.
          score: --weights PRS_CS_FILE --chromosome 1..22 --model-id NAME
               --missing mean|omit --absent fail|skip --ambiguous keep|drop --mhc none|START-END
               Use per-allele PRS-CS effects on one autosome. Mean requires an adequate reference cohort.
          All original runs: [--threads 1 --memory-mib 768 --timeout-seconds 3600]
        See docs/literature/plink-dosage.md. Missing prerequisites skip with exit 3.
        Failures return 2. Inspect WARNINGS.md and rerun in a new directory.
        """;
    private static final Set<String> BASE = Set.of("task","operation","options-file","out");
    private static final Set<String> PANEL = Set.of("pfile","vcf","dosage","bgen","ref-mode","sample",
            "home","timeout-seconds","threads","memory-mib");
    private static final Map<String,Set<String>> EXTRA = Map.of(
            "score",Set.of("engine","weights","chromosome","model-id","missing","absent","ambiguous","mhc"),
            "score-combine",Set.of("parts","scope","standardize","pcs"),
            "glm",Set.of("engine","cohort","model","binary-coding","covariates","profile","contrasts","missing"),
            "ld",Set.of("engine","stat","allele-order","ld-mode"),
            "clump",Set.of("engine","profile","association","ld-mode","clump-p1","clump-p2","clump-r2","clump-kb"),
            "cohort-qc",Set.of("summary","cases","controls"));
    static final Set<String> ALLOWED;
    static {
        var all = new HashSet<>(BASE);
        all.addAll(PANEL);
        EXTRA.values().forEach(all::addAll);
        ALLOWED = Set.copyOf(all);
    }

    private final Map<String,String> o;
    private final Path dir;
    private final Map<String,Object> manifest;
    private final List<String> warnings;
    private final Map<String,AnalysisFileSupport.Pin> pins = new LinkedHashMap<>();
    private PlinkRuntime runtime;
    private String prefix;
    private boolean p107;

    private PlinkDosageCli(Map<String,String> options, Path directory, Map<String,Object> manifest,
                           List<String> warnings) {
        this.o = options;
        this.dir = directory;
        this.manifest = manifest;
        this.warnings = warnings;
    }

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var options = parsed.options();
        int[] code = {0};
        var warnings = new ArrayList<String>();
        try {
            externalTransaction(options,"plink-tools dosage",(root,metadata) -> {
                Path work = Files.createDirectory(root.resolve("work"));
                if (parsed.recipeSha256() != null) metadata.put("options_file_sha256",parsed.recipeSha256());
                try {
                    new PlinkDosageCli(options,work,metadata,warnings).execute();
                } catch (InterruptedException ex) {
                    Thread.currentThread().interrupt();
                    throw ex;
                } catch (PlinkRuntime.Unavailable ex) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + ex.getMessage() + ". " + PlinkRuntime.setup());
                } catch (VariantScoreAnalysis.Unavailable ex) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + ex.getMessage() + ". Restore the required input and choose a new directory.");
                } catch (Exception ex) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + ex.getMessage() + ". Review inputs, options and any retained PLINK logs. Retry in a new directory.");
                }
                try (var files = Files.list(work)) {
                    for (var f : files.toList()) {
                        String name = f.getFileName().toString();
                        if (code[0] == 0 || name.endsWith(".log") || name.endsWith(".stderr") || name.endsWith(".stdout"))
                            Files.move(f,root.resolve(name));
                        else if (name.matches("contrast-[1-9][0-9]*") && Files.isRegularFile(f.resolve("result.log"))) {
                            Path diagnostics = Files.createDirectory(root.resolve(name));
                            Files.move(f.resolve("result.log"), diagnostics.resolve("result.log"));
                        }
                    }
                }
                removeTree(work);
                String state = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                metadata.put("analysis_status",state);
                metadata.put("warnings",warnings);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+state+"\",\"exit_code\":"+code[0]+"}\n");
                if (!warnings.isEmpty()) Files.writeString(root.resolve("WARNINGS.md"),
                        "# PLINK dosage " + state + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            warnings.forEach(err::println);
            if (code[0] == 0) out.println("Wrote dosage " + options.get("operation") + " to " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check plink-tools --task dosage --help.");
            return 2;
        }
    }

    private Path pin(String name,Path path) throws IOException {
        var input = AnalysisFileSupport.Pin.read(path.toAbsolutePath().normalize());
        manifest.put(name+"_sha256",input.sha256());
        pins.put(name,input);
        return input.path();
    }

    private Path file(String name) throws IOException { return pin(name,Path.of(required(o,name))); }

    private void execute() throws Exception {
        String op = required(o,"operation");
        if (!EXTRA.containsKey(op)) throw new IOException("Select glm, ld, clump, cohort-qc, score or score-combine");
        var allowed = new HashSet<>(BASE);
        allowed.addAll(EXTRA.get(op));
        if (!op.equals("cohort-qc") && !op.equals("score-combine")) allowed.addAll(PANEL);
        PlinkToolsCli.validateOptions(o,allowed);
        manifest.put("dosage_operation",op);
        if (op.equals("score-combine")) {
            manifest.put("engine","java");
            PlinkScoreParts.combine(file("parts"),o.containsKey("pcs") ? file("pcs") : null,
                    required(o,"scope"),required(o,"standardize"),dir,manifest,warnings,this::pin);
        } else if (op.equals("cohort-qc")) {
            manifest.put("engine","java");
            PlinkDosageQc.run(file("summary"),dir,integer(o,"cases",0,1,Integer.MAX_VALUE),
                    integer(o,"controls",0,1,Integer.MAX_VALUE),manifest,warnings);
        } else {
            p107 = o.getOrDefault("profile","standard").equals("p107");
            if (!p107 && !"standard".equals(o.getOrDefault("profile","standard")))
                throw new IOException("Select --profile standard or p107");
            if (Set.of("vcf","bgen","pfile").stream().filter(o::containsKey).count() != 1 ||
                    o.containsKey("vcf") != o.containsKey("dosage") || o.containsKey("bgen") != o.containsKey("ref-mode")
                    || o.containsKey("sample") && !o.containsKey("bgen"))
                throw new IOException("Choose --pfile, --vcf with --dosage, or --bgen with --ref-mode and optional --sample");
            if (op.equals("glm")) {
                if (o.containsKey("contrasts") != o.containsKey("missing"))
                    throw new IOException("Supply --missing error|exclude and --contrasts together for dosage GLM");
                if (o.containsKey("contrasts") && (p107 || required(o, "model").equals("linear")))
                    throw new IOException("Multiple dosage contrasts require a binary model and the standard profile");
            }
            if ("native".equals(o.get("engine"))) {
                for (var name : List.of("pfile","home","threads","timeout-seconds","memory-mib"))
                    if (o.containsKey(name)) throw new IOException("--" + name + " requires --engine plink2");
                Path panel = file(o.containsKey("vcf") ? "vcf" : "bgen");
                Path sample = o.containsKey("sample") ? file("sample") : null;
                if (op.equals("score"))
                    PlinkNativeScore.run(o, file("weights"), panel, sample, dir, manifest, warnings);
                else if (op.equals("ld") || op.equals("clump"))
                    PlinkNativeLd.run(o, panel, sample, op.equals("clump") ? file("association") : null,
                            p107, dir, manifest, warnings);
                else
                    PlinkNativeDosage.run(o, file("cohort"), panel, sample, p107, dir, manifest, warnings);
            } else {
                if (!"plink2".equals(o.getOrDefault("engine","plink2")))
                    throw new IOException("Select --engine native or plink2 for dosage GLM, scoring, LD or clumping");
                upstream(op);
            }
        }
        for (var input : pins.values()) {
            input.check();
            if (!hash(input.path()).equals(input.sha256())) throw new IOException("Input changed during analysis " + input.path());
        }
    }

    private void upstream(String op) throws Exception {
        String home = o.getOrDefault("home",System.getenv("JLINALG_PLINK_HOME"));
        if (home == null || home.isBlank()) throw new PlinkRuntime.Unavailable("No PLINK runtime home supplied",null);
        runtime = new PlinkRuntime(Path.of(home),"plink2",dir,manifest);
        prepare();
        Path base = Path.of(prefix);
        if (!base.isAbsolute()) base = dir.resolve(base);
        var markers = PlinkDosageReports.markers(Path.of(base+".pvar"),op.equals("glm") && p107);
        manifest.put("autosomal_markers",markers.size());
        switch (op) {
            case "score" -> score(Path.of(base+".psam"),markers);
            case "glm" -> glm(Path.of(base+".psam"),markers);
            case "ld" -> ld(markers);
            case "clump" -> clump(markers);
            default -> throw new AssertionError();
        }
        runtime.verify();
        if (!o.containsKey("pfile")) {
            // Retain reports and logs. The imported copy is reproducible from its pinned source.
            for (String ext : List.of(".pgen",".pgen.pgi",".pvar",".psam"))
                Files.deleteIfExists(dir.resolve("imported"+ext));
        }
    }

    private void original(List<String> args, String output, String stage) throws Exception {
        args.addAll(List.of("--threads",Integer.toString(integer(o,"threads",1,1,1024)),
                "--memory",Integer.toString(integer(o,"memory-mib",768,640,Integer.MAX_VALUE)),"--out",output));
        runtime.execute(args,dir,stage,integer(o,"timeout-seconds",3600,1,86400));
        Path stderr = dir.resolve(stage+".stderr");
        if (Files.size(stderr) != 0) {
            try (var reader = Files.newBufferedReader(stderr)) {
                String first = reader.readLine();
                warnings.add("WARNING. PLINK " + stage + " wrote diagnostics. Review " + stage+".stderr and "
                        +output+".log before using results. "+first);
            }
        }
    }

    private void prepare() throws Exception {
        if (o.containsKey("pfile")) {
            prefix = Path.of(required(o,"pfile")).toAbsolutePath().normalize().toString();
            for (String ext : List.of("pgen","pvar","psam")) pin(ext,Path.of(prefix+"."+ext));
            Path index = Path.of(prefix+".pgen.pgi");
            if (Files.exists(index)) pin("pgi",index);
            warnings.add("WARNING. A PGEN fileset can contain only hard calls. Verify that the supplied panel retains the intended dosages.");
            return;
        }
        var args = new ArrayList<String>();
        if (o.containsKey("vcf")) {
            Path vcf = file("vcf");
            String field = required(o,"dosage");
            if (!Set.of("DS","GP").contains(field)) throw new IOException("Choose --dosage DS or GP");
            PlinkDosageReports.checkVcf(vcf,field,manifest,warnings);
            args.addAll(List.of("--vcf",vcf.toString(),"dosage="+(field.equals("GP") ? "GP-force" : "DS")));
        } else {
            String ref = required(o,"ref-mode");
            if (!Set.of("ref-first","ref-last").contains(ref)) throw new IOException("Declare --ref-mode ref-first or ref-last");
            args.addAll(List.of("--bgen",file("bgen").toString(),ref));
            if (o.containsKey("sample")) args.addAll(List.of("--sample",file("sample").toString()));
        }
        args.addAll(List.of("--make-pgen","--autosome"));
        prefix = "imported";
        original(args,prefix,"import");
    }

    private ArrayList<String> panel() {
        return new ArrayList<>(List.of("--pfile",prefix,"--autosome"));
    }

    private void score(Path psam, Map<String,PlinkDosageReports.Marker> markers) throws Exception {
        var spec = PlinkScoreParts.Spec.parse(o);
        int count = PlinkScoreWeights.prepare(file("weights"),spec.chr(),markers,spec.absent().equals("skip"),
                dir,warnings,spec);
        var args = panel();
        args.addAll(List.of("--score","weights.tsv","1","2","3","header-read","list-variants",
                "cols=fid,nallele,denom,dosagesum,scoreavgs,scoresums"));
        if (spec.missing().equals("omit")) args.add("no-mean-imputation");
        else warnings.add("WARNING. PLINK estimates allele frequencies from the panel for mean imputation. "
                + "Check ancestry and founder counts. Supply an adequate cohort or explicitly choose --missing omit.");
        original(args,"result","score");
        PlinkScoreParts.finish(spec,count,psam,dir,manifest,warnings);
    }

    private void glm(Path psam, Map<String,PlinkDosageReports.Marker> markers) throws Exception {
        String model = required(o,"model");
        if (!Set.of("linear","logistic","firth","firth-fallback").contains(model))
            throw new IOException("Choose linear, logistic, firth or firth-fallback");
        if (o.containsKey("contrasts")) {
            contrasts(psam, markers, model);
            return;
        }
        var info = PlinkDosageCohort.prepare(psam,file("cohort"),dir,model,required(o,"binary-coding"),
                required(o,"covariates"),warnings);
        if (p107 && (!model.equals("firth-fallback") || info.covariates().isEmpty()))
            throw new IOException("P107 requires --model firth-fallback and declared cohort covariates");
        manifest.put("samples",info.total());
        manifest.put("included",info.used());
        manifest.put("covariate_aliases",info.covariates());
        if (!model.equals("linear")) manifest.put("cases",info.cases());
        fit(model, info, markers, "", "glm", manifest);
    }

    private void fit(String model, PlinkDosageCohort.Info info, Map<String,PlinkDosageReports.Marker> markers,
                     String folder, String stage, Map<String,Object> report) throws Exception {
        var args = panel();
        args.addAll(List.of("--keep",folder+"keep.tsv","--pheno",folder+"phenotype.tsv","--pheno-name","TRAIT",
                "--no-psam-pheno","--no-categorical","--no-input-missing-phenotype"));
        if (!info.covariates().isEmpty())
            args.addAll(List.of("--covar",folder+"covariates.tsv","--covar-name",String.join(",",info.covariates())));
        if (p107) args.addAll(List.of("--exclude-if-info","R2 < 0.3","--mac","1"));
        args.addAll(List.of("--glm","hide-covar","pheno-ids"));
        if (!folder.isEmpty()) args.add("omit-ref");
        if (info.covariates().isEmpty()) args.add("allow-no-covars");
        if (!model.equals("linear")) args.add(model.equals("logistic") ? "no-firth" : model);
        args.add(p107 ? "cols=+a1freq,+a1freqcc,+a1count,+totallele,+a1countcc,+totallelecc"
                : "cols=chrom,pos,ref,alt,a1freq,"+(model.equals("firth-fallback") ? "firth," : "")+"test,nobs,orbeta,se,tz,p,err");
        original(args,folder+"result",stage);
        PlinkDosageReports.glm(dir.resolve(folder),model,info,markers,report,warnings,p107);
    }

    private void contrasts(Path psam, Map<String,PlinkDosageReports.Marker> markers, String model) throws Exception {
        var ids = PlinkDosageCohort.axis(psam);
        var cov = PlinkGlmInputs.covariates(required(o, "covariates"));
        var names = PlinkContrasts.names(required(o, "contrasts"), cov);
        var groups = PlinkContrasts.read(file("cohort"), ids, names, cov,
                required(o, "binary-coding"), required(o, "missing"));
        var panels = new ArrayList<PlinkStrata.Panel>();
        for (String name : names) panels.add(PlinkContrasts.panel(name, groups.get(name), cov.size(), false));
        PlinkContrasts.audit(dir, ids.size(), groups, panels, manifest, warnings);
        manifest.put("samples", ids.size());
        manifest.put("effect_allele", "ALT (omit-ref)");
        manifest.put("covariate_columns", cov);
        var reports = new LinkedHashMap<String,Object>();
        manifest.put("contrast_results", reports);
        try (var combined = Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            int j = 0;
            for (var panel : panels) {
                String folder = "contrast-" + (++j);
                Path target = Files.createDirectory(dir.resolve(folder));
                var info = PlinkDosageCohort.writePanel(target, ids, panel, groups.get(panel.group()));
                var report = new LinkedHashMap<String,Object>();
                reports.put(panel.group(), report);
                report.put("directory", folder);
                report.put("included", info.used());
                report.put("cases", info.cases());
                report.put("covariate_aliases", info.covariates());
                try {
                    fit(model, info, markers, folder + "/", "glm-" + j, report);
                    try (var results = Files.newBufferedReader(target.resolve("results.tsv"))) {
                        String header = results.readLine();
                        if (j == 1) combined.write("stratum\t" + header + "\n");
                        for (String row; (row = results.readLine()) != null;) {
                            String[] fields = row.split("\t", 5);
                            if (!fields[2].equals(fields[3]))
                                throw new IOException("Expected ALT effect allele at " + fields[0]);
                            combined.write(panel.group() + "\t" + row + "\n");
                        }
                    }
                } catch (IOException ex) {
                    throw new IOException("Check contrast " + panel.group() + " and glm-" + j
                            + " diagnostics. " + ex.getMessage(), ex);
                }
            }
        }
    }

    private void ld(Map<String,PlinkDosageReports.Marker> markers) throws Exception {
        String stat = o.getOrDefault("stat","r"), order = o.getOrDefault("allele-order","ref");
        if (!Set.of("r","r2").contains(stat) || !Set.of("ref","major").contains(order))
            throw new IOException("Choose --stat r|r2 and --allele-order ref|major");
        long n = markers.size();
        if (n > 400_000 || 8*n*n > Files.getFileStore(dir).getUsableSpace())
            throw new IOException("Select a smaller locus for square LD. At least 8 bytes per matrix cell are required");
        var args = panel();
        String mode = ldMode(o, false);
        manifest.put("ld_mode", mode);
        if (mode.equals("haplotype")) warnExternalPhase();
        args.addAll(List.of("--"+stat+(mode.equals("haplotype") ? "-phased" : "-unphased"),"square","bin"));
        if (order.equals("ref")) args.add("ref-based");
        args.addAll(List.of("--freq","counts","--missing","variant-only","vcols=chrom,pos,nmissdosage,nmiss,nobs"));
        original(args,"panel","ld");
        PlinkDosageReports.matrix(dir,stat,order,markers,manifest,warnings);
    }

    private void warnExternalPhase() {
        warnings.add("WARNING. The pinned PLINK 2 build gave different LD on a control with missing calls "
                + "when a fractional marker was added. Check sample overlap and repeat critical pairs in isolation.");
    }

    static String ldMode(Map<String,String> options, boolean clump) throws IOException {
        String mode = clump ? required(options, "ld-mode") : options.getOrDefault("ld-mode", "unphased");
        if (!Set.of("unphased","haplotype").contains(mode)) throw new IOException("Choose --ld-mode unphased or haplotype");
        return mode;
    }

    private void clump(Map<String,PlinkDosageReports.Marker> markers) throws Exception {
        String mode = ldMode(o, true);
        manifest.put("ld_mode", mode);
        if (mode.equals("haplotype")) warnExternalPhase();
        if (p107 && o.keySet().stream().anyMatch(k -> k.startsWith("clump-")))
            throw new IOException("Use standard profile to change clumping settings");
        for (String option : List.of("clump-p1","clump-p2","clump-r2","clump-kb")) {
            if (!o.containsKey(option)) continue;
            double x = number(o,option,0);
            if (x < 0 || (!option.equals("clump-kb") && x > 1) ||
                    (option.equals("clump-kb") && x == 0))
                throw new IOException("Require positive window and probabilities in [0,1]. Check --"+option);
        }
        var args = panel();
        args.addAll(List.of("--clump","candidates.tsv","--clump-p1",o.getOrDefault("clump-p1",p107 ? "2.5e-8" : "0.0001"),
                "--clump-p2",o.getOrDefault("clump-p2",p107 ? "1" : "0.01"),
                "--clump-r2",o.getOrDefault("clump-r2",p107 ? "0.01" : "0.5"),
                "--clump-kb",o.getOrDefault("clump-kb",p107 ? "500" : "250")));
        if (mode.equals("unphased")) args.add("--clump-unphased");
        int submitted = PlinkDosageReports.candidates(file("association"),dir,markers,p107,manifest);
        if (p107 && submitted < (int)manifest.get("association_rows"))
            warnings.add("WARNING. P107 candidate exclusions are recorded in candidate-audit.tsv. Check INFO and significance before interpreting clumps.");
        if (submitted == 0) {
            warnings.add("WARNING. No candidates passed the P107 thresholds. Inspect candidate-audit.tsv. Clumping was skipped.");
            manifest.put("index_count",0);
            return;
        }
        original(args,"result","clump");
        PlinkDosageReports.clumps(dir,markers,manifest,warnings);
    }
}
