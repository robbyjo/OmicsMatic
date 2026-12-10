/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs source-identified APEX on real cis inputs and preserves its original indexed files and result tables. */
final class ApexQtlOriginal {
    private ApexQtlOriginal() {}
    static final String HISTORICAL_SHA = "ab417f08d69fe0b67fd2b9d2ae5ba22d304aa8a0370f0b36269676b06bc69733";
    static final String SOURCE = "c8ff6b38b202919c34df41bc94809e96fee857ff";
    static final String SOURCE_ARCHIVE = "8a84136cc13f51723920e1cf4767034dc92158b3c3634cab6b13cd1d2c505356";
    static final String BINARY_COMMIT = "63b605e00766141693a69eee6d630ad8ec3b9de0";
    static final List<String> COV_FILES = List.of(".vcov.bin",".vcov.idx.gz");
    static final List<String> CIS_FILES = List.of(".cis_gene_table.txt.gz",".cis_sumstats.txt.gz");
    private static final Set<String> OPS = Set.of("cohort-original","store-original","cis-original","marginal-original","stepwise-original");
    private static final Set<String> FLAGS = Set.of("rank-normal","rank-normal-residuals","backward","acat-threshold");
    private static final String SETUP = "Run tools/literature/apex/install_original.py, then supply --apex PATH or APEX_BIN. See docs/literature/apex/ORIGINAL.md";
    private static final String HELP = """
            apex-qtl cohort-original --vcf FILE --expression BED.gz [--covariates FILE] --out NEW
              store-original builds covariate-adjusted LD; cis-original produces indexed cis scores.
              cohort-original generates both tables under the same prefix cohort.
              --field GT|DS --rank-normal --rank-normal-residuals --window BP --region CHR:START-END
            apex-qtl marginal-original --cohorts FILE [--weight ivw0|ivw1] --out NEW
            apex-qtl stepwise-original --cohorts FILE [--pvalue P --rsq R --max-model N --backward] --out NEW
              Stepwise uses homogeneous effects, raw marginal p-value entry and IVW-0.
              --acat-threshold selects the original gene-level ACAT threshold. --backward uses --pvalue for removal.
              --cohorts is a two-column TSV (study, prefix) with one complete APEX prefix per study.
              All operations accept --apex PATH, --threads N, --timeout-seconds N.
            """;

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (!OPS.contains(op)) { err.println("FAIL2. Unknown original APEX operation " + op); return 2; }
        if (args.length == 0 || (args.length == 1 && Set.of("-h","--help","help").contains(args[0]))) {
            out.print(HELP); return 0;
        }
        try {
            Set<String> keys = new HashSet<>(Set.of("apex","out","timeout-seconds","threads","window","region"));
            boolean meta = op.equals("marginal-original") || op.equals("stepwise-original");
            if (meta) {
                keys.add("cohorts");
                if (op.equals("marginal-original")) keys.add("weight");
                else keys.addAll(Set.of("pvalue","rsq","max-model","backward","acat-threshold"));
            } else {
                keys.addAll(Set.of("vcf","covariates","field"));
                if (!op.equals("store-original")) keys.addAll(Set.of("expression","rank-normal","rank-normal-residuals"));
            }
            var parsed = new ArrayList<String>();
            for (String arg : args) {
                parsed.add(arg);
                if (arg.startsWith("--") && FLAGS.contains(arg.substring(2))) parsed.add("true");
            }
            var opts = FollowupSupport.options(parsed.toArray(String[]::new),keys);
            return VariantScoreAnalysis.execute("apex-qtl",op,opts,out,err,
                    (dir,m,w)->execute(op,opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See apex-qtl " + op + " --help."); return 2;
        }
    }

    private static void execute(String op, Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        String runtime = opts.getOrDefault("apex",System.getenv("APEX_BIN"));
        if (runtime == null || runtime.isBlank()) throw new VariantScoreAnalysis.Unavailable("Original APEX unavailable. " + SETUP);
        Path exe = Path.of(runtime).toAbsolutePath().normalize();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe))
            throw new VariantScoreAnalysis.Unavailable("Missing executable. " + SETUP);
        String hash = FollowupSupport.hash(exe);
        String commit = identify(exe,hash);
        m.put("original_commit",commit); m.put("original_executable_sha256",hash);
        var cfg = new ArrayList<String>();
        cfg.addAll(List.of("--threads",Integer.toString(FollowupSupport.integer(opts,"threads",1,1,4096)),
                "--window",Integer.toString(FollowupSupport.integer(opts,"window",1000000,1,Integer.MAX_VALUE))));
        if (opts.containsKey("region")) cfg.addAll(List.of("--region",opts.get("region")));
        if (op.equals("stepwise-original") || op.equals("marginal-original"))
            meta(op,opts,dir,exe,cfg,m,warnings);
        else cohort(op,opts,dir,exe,cfg,m,warnings);
        if (!FollowupSupport.hash(exe).equals(hash)) throw new IOException("The APEX executable changed during analysis");
    }

    private static String identify(Path exe, String hash) throws IOException {
        if (hash.equals(HISTORICAL_SHA)) return BINARY_COMMIT;
        Path receipt = Path.of(exe + ".source.properties");
        if (Files.isRegularFile(receipt)) {
            Properties p = new Properties();
            try (var in = Files.newInputStream(receipt)) { p.load(in); }
            if (SOURCE.equals(p.getProperty("source_commit")) && SOURCE_ARCHIVE.equals(p.getProperty("archive_sha256"))
                    && hash.equals(p.getProperty("binary_sha256"))) return SOURCE;
        }
        throw new VariantScoreAnalysis.Unavailable("Unrecognized binary or source-build receipt. " + SETUP);
    }

    private static void cohort(String op, Map<String,String> opts, Path dir, Path exe, List<String> cfg,
                               Map<String,Object> m, List<String> warnings) throws Exception {
        var files = new LinkedHashMap<Path,String>();
        Path vcf = record(Path.of(FollowupSupport.required(opts,"vcf")),files);
        recordIndex(vcf,files);
        String field = opts.getOrDefault("field","GT").toUpperCase(Locale.ROOT);
        if (!Set.of("GT","DS").contains(field)) throw new IOException("Choose --field GT or DS");
        var input = new ArrayList<>(List.of("--vcf",vcf.toString(),"--field",field,"--out","cohort"));
        if (opts.containsKey("covariates"))
            input.addAll(List.of("--cov",record(Path.of(opts.get("covariates")),files).toString()));
        input.addAll(cfg);
        Path prefix = dir.resolve("cohort");
        Path bed = null;
        if (!op.equals("store-original")) {
            bed = record(Path.of(FollowupSupport.required(opts,"expression")),files); recordIndex(bed,files);
        }
        if (!op.equals("cis-original")) {
            var cmd = new ArrayList<>(List.of(exe.toString(),"store","--make-vcov")); cmd.addAll(input);
            launch(cmd,dir,opts,"store",warnings);
            for (String suffix : COV_FILES) product(prefix,suffix);
            requireIndex(Path.of(prefix+".vcov.idx.gz"));
        }
        if (bed != null) {
            var cmd = new ArrayList<>(List.of(exe.toString(),"cis","--bed",bed.toString(),"--long")); cmd.addAll(input);
            if (opts.containsKey("rank-normal")) cmd.add("--rankNormal");
            if (opts.containsKey("rank-normal-residuals")) cmd.add("--rankNormal-resid");
            launch(cmd,dir,opts,"cis",warnings);
            for (String suffix : CIS_FILES) requireIndex(product(prefix,suffix));
            inspect(product(prefix,".cis_long_table.txt.gz"),false,m,warnings);
        }
        verify(files,m);
    }

    private static void meta(String op, Map<String,String> opts, Path dir, Path exe, List<String> cfg,
                             Map<String,Object> m, List<String> warnings) throws Exception {
        var files = new LinkedHashMap<Path,String>();
        Path input = record(Path.of(FollowupSupport.required(opts,"cohorts")),files);
        var studies = new LinkedHashMap<String,Path>();
        try (var reader = FollowupSupport.textReader(input)) {
            if (!"study\tprefix".equals(reader.readLine())) throw new IOException("Expected a study and prefix TSV header");
            for (String row; (row = reader.readLine()) != null;) {
                String[] f = row.split("\t",-1);
                if (f.length!=2 || f[0].isBlank() || f[1].isBlank()) throw new IOException("Incomplete APEX study/prefix row");
                Path prefix = input.getParent().resolve(f[1]).normalize();
                if (prefix.toString().contains(",") || studies.containsValue(prefix) || studies.putIfAbsent(f[0],prefix)!=null)
                    throw new IOException("Use unique study labels and prefixes without commas");
                for (String suffix : CIS_FILES) recordIndex(record(Path.of(prefix+suffix),files),files);
                for (String suffix : COV_FILES) record(Path.of(prefix+suffix),files);
                recordIndex(Path.of(prefix+".vcov.idx.gz"),files);
            }
        }
        if (studies.isEmpty()) throw new IOException("Supply at least one study prefix");
        String prefixes = String.join(",",studies.values().stream().map(Path::toString).toList());
        var cmd = new ArrayList<>(List.of(exe.toString(),"meta","--sumstats",prefixes,"--out","meta")); cmd.addAll(cfg);
        boolean step = op.equals("stepwise-original");
        if (step) {
            double pv = FollowupSupport.number(opts,"pvalue",1e-5), rsq=FollowupSupport.number(opts,"rsq",0.7);
            if (!(pv>0 && pv<=1 && rsq>0 && rsq<1)) throw new IOException("Use --pvalue in (0,1] and --rsq in (0,1)");
            cmd.addAll(List.of("--stepwise","--weights","IVW-0","--pvalue",Double.toString(pv),"--rsq",Double.toString(rsq)));
            if (!opts.containsKey("acat-threshold")) cmd.add("--use-marginal-pval");
            if (opts.containsKey("max-model"))
                cmd.addAll(List.of("--max-model",Integer.toString(FollowupSupport.integer(opts,"max-model",10,1,Integer.MAX_VALUE))));
            if (opts.containsKey("backward")) cmd.addAll(List.of("--backward",Double.toString(pv)));
        } else {
            String weight = opts.getOrDefault("weight","ivw0").toLowerCase(Locale.ROOT);
            if (!Set.of("ivw0","ivw1").contains(weight)) throw new IOException("Choose --weight ivw0 or ivw1");
            cmd.addAll(List.of("--meta","--weights",weight.equals("ivw0")?"IVW-0":"IVW-1"));
        }
        launch(cmd,dir,opts,"meta",warnings);
        m.put("study_order",new ArrayList<>(studies.keySet()));
        Path result=product(dir.resolve("meta"),step?".cis_meta.stepwise.tsv":".cis_meta.svar.tsv");
        inspect(result,step,m,warnings,step && !opts.containsKey("acat-threshold")
                ? FollowupSupport.number(opts,"pvalue",1e-5) : Double.NaN);
        if (!step && !opts.containsKey("region")) checkTerminalRows(studies,result,files,m,warnings);
        verify(files,m);
    }

    private record Last(String chromosome,int position,String ref,String alt) {}

    /** Compare actual marginal membership only when every cohort has a complete long table. */
    private static void checkTerminalRows(Map<String,Path> studies,Path result,Map<Path,String> files,
                                          Map<String,Object> m,List<String> warnings) throws IOException {
        Map<String,Last> common=null;
        for (Path prefix:studies.values()) {
            Path longTable=Path.of(prefix+".cis_long_table.txt.gz");
            if (!Files.isRegularFile(longTable)) {
                m.put("terminal_variant_check","cohort long tables unavailable"); return;
            }
            record(longTable,files);
            var last=new HashMap<String,Last>();
            try (var in=FollowupSupport.textReader(longTable)) {
                String header=in.readLine();
                if (header==null || !header.startsWith("#chrom\tpos\tref\talt\tgene\t")) {
                    m.put("terminal_variant_check","unrecognized optional long table"); return;
                }
                for (String row; (row=in.readLine())!=null;) {
                    if (row.isBlank()) continue;
                    String[] f=row.split("\t",6);
                    if (f.length<6) throw new IOException("Truncated cohort cis long table");
                    Last v=new Last(f[0],Integer.parseInt(f[1]),f[2],f[3]);
                    last.merge(f[4],v,(left,right)->left.position()>right.position()?left:right);
                }
            }
            if (common==null) common=new HashMap<>(last);
            else common.entrySet().removeIf(e->!e.getValue().equals(last.get(e.getKey())));
        }
        Set<String> tested=new HashSet<>(), present=new HashSet<>();
        try (var in=FollowupSupport.textReader(result)) {
            String h=in.readLine();
            if (h==null || !h.startsWith("#chr\tpos\tref\talt\tgene\t")) {
                m.put("terminal_variant_check","unrecognized marginal coordinates"); return;
            }
            for (String row; (row=in.readLine())!=null;) {
                if (row.isBlank()) continue;
                String[] f=row.split("\t",6);
                Last terminal=common.get(f[4]);
                if (terminal!=null) {
                    tested.add(f[4]);
                    if (terminal.equals(new Last(f[0],Integer.parseInt(f[1]),f[2],f[3]))) present.add(f[4]);
                }
            }
        }
        int eligible=tested.size();
        tested.removeAll(present);
        m.put("tested_genes_with_common_cohort_terminal_variant",eligible);
        m.put("terminal_cohort_variants_absent_in_marginal_output",tested.size());
        if (!tested.isEmpty()) warnings.add("The raw APEX marginal table omits the highest-position tested cis variant shared by all cohorts for "
                +tested.size()+" of "+eligible+" comparable genes. Inspect the original per-cohort cis long tables before interpreting missing marginal associations.");
    }

    private static Path record(Path path, Map<Path,String> files) throws IOException {
        Path p = path.toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing required APEX input " + p);
        files.put(p,FollowupSupport.hash(p)); return p;
    }
    private static Path index(Path p) {
        Path csi=Path.of(p+".csi"),tbi=Path.of(p+".tbi");
        return Files.isRegularFile(csi)?csi:Files.isRegularFile(tbi)?tbi:null;
    }
    private static void requireIndex(Path p) throws IOException {
        if (index(p)==null) throw new IOException("APEX omitted the expected CSI/TBI index for "+p.getFileName());
    }
    private static void recordIndex(Path p, Map<Path,String> files) throws IOException {
        Path idx=index(p);
        if (idx==null) throw new VariantScoreAnalysis.Unavailable("Supply a coordinate-sorted, correctly indexed input (.csi or .tbi) for "+p);
        record(idx,files);
    }
    private static void verify(Map<Path,String> files,Map<String,Object> m) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        for (var f:files.entrySet()) {
            if (!f.getValue().equals(FollowupSupport.hash(f.getKey()))) throw new IOException("Input changed: "+f.getKey());
            hashes.put(f.getKey().toString(),f.getValue());
        }
        m.put("original_input_sha256",hashes);
    }
    private static Path product(Path prefix,String suffix) throws IOException {
        Path p=Path.of(prefix+suffix);
        if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("APEX omitted "+p.getFileName());
        return p;
    }

    static void inspect(Path path,boolean conditional,Map<String,Object> m,List<String> warnings) throws IOException {
        inspect(path,conditional,m,warnings,Double.NaN);
    }

    static void inspect(Path path,boolean conditional,Map<String,Object> m,List<String> warnings,double entryP) throws IOException {
        long rows=0, invalid=0, failedEntry=0;
        Set<String> genes=new HashSet<>();
        try (var reader=FollowupSupport.textReader(path)) {
            String header=reader.readLine();
            if (header==null) throw new IOException("Missing APEX result header");
            var columns=Arrays.asList(header.replaceFirst("^#","").split("\t",-1));
            int gene=columns.indexOf("gene"),beta=columns.indexOf("beta"),se=columns.indexOf("se");
            int pv=columns.indexOf(conditional?"pval_joint":"pval");
            int signal=columns.indexOf("signal"), entry=columns.indexOf("pval_stepwise");
            if (Double.isFinite(entryP) && (signal<0 || entry<0)) throw new IOException("Missing APEX stepwise entry columns");
            if (gene<0 || beta<0 || se<0 || pv<0) throw new IOException("Unexpected APEX result columns: "+header);
            for (String row; (row=reader.readLine())!=null;) {
                if (row.isBlank()) continue;
                String[] f=row.split("\t",-1);
                if (f.length!=columns.size()) throw new IOException("Truncated APEX association row");
                rows++; genes.add(f[gene]);
                if (Double.isFinite(entryP) && f[signal].startsWith("1:")) {
                    try {
                        if (Double.parseDouble(f[entry])>entryP) failedEntry++;
                    } catch (NumberFormatException ignored) { /* Upstream may emit NA for an untestable step. */ }
                }
                try {
                    double b=Double.parseDouble(f[beta]),s=Double.parseDouble(f[se]),p=Double.parseDouble(f[pv]);
                    if (!(Double.isFinite(b) && Double.isFinite(s) && s>0 && p>=0 && p<=1)) invalid++;
                } catch (NumberFormatException ex) { invalid++; }
            }
        }
        m.put("original_result_rows",rows); m.put("original_result_genes",genes.size());
        m.put("original_nonfinite_or_untestable_rows",invalid);
        if (Double.isFinite(entryP)) {
            m.put("initial_signals_above_requested_entry_pvalue",failedEntry);
            if (failedEntry>0) warnings.add("APEX returned an initial lead for "+failedEntry+" genes with pval_stepwise above the requested entry threshold. "
                    +"Inspect pval_stepwise before counting these leads as threshold-supported discoveries.");
        }
        if (rows==0) warnings.add(conditional?"APEX selected no signals. Check eligible variants, entry threshold and LD."
                :"APEX emitted no marginal estimates. Check study sample overlap, gene coordinates and the cis window.");
        if (invalid>0) warnings.add(invalid+" original result rows lack a finite effect, positive SE or valid p-value. Inspect the raw table before interpreting these rows.");
    }

    private static void launch(List<String> cmd,Path dir,Map<String,String> opts,String stage,List<String> warnings) throws Exception {
        Path log=dir.resolve(stage+".log");
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
        Process process;
        try {
            process=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Cannot start APEX. "+SETUP); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("APEX "+stage+" exceeded --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue()!=0) {
            String diagnostic;
            try (var f=new RandomAccessFile(log.toFile(),"r")) {
                f.seek(Math.max(0,f.length()-2200));byte[] b=new byte[(int)(f.length()-f.getFilePointer())];f.readFully(b);
                diagnostic=new String(b,StandardCharsets.UTF_8).replaceAll("\\x1b\\[[;?0-9]*[a-zA-Z]","").strip();
            }
            if (diagnostic.contains("error while loading shared libraries"))
                throw new VariantScoreAnalysis.Unavailable("Install the listed runtime library: "+diagnostic);
            throw new IOException("APEX "+stage+" exited "+process.exitValue()+". "+diagnostic);
        }
        try (var logs=Files.lines(log,StandardCharsets.ISO_8859_1)) {
            logs.map(String::strip).filter(l->l.toLowerCase(Locale.ROOT).startsWith("warning"))
                    .distinct().limit(12).forEach(l->warnings.add("APEX "+stage+": "+l));
        }
    }
}
