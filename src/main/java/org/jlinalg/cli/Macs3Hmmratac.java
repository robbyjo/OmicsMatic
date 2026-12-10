/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Runs the MACS3 implementation on fragment alignments using the unmodified 3.0.3 executable. */
final class Macs3Hmmratac {
    private Macs3Hmmratac() {}

    static final String SETUP = "Install MACS3==3.0.3 in a private Python environment, e.g. "
            + "python3 -m venv macs3-env && macs3-env/bin/python -m pip install 'MACS3==3.0.3'. "
            + "Pass --macs3 /absolute/path/to/macs3-env/bin/macs3 or set MACS3_EXECUTABLE. "
            + "Use a supported Linux host with a C compiler if pip must build the extension.";
    static final String HELP = """
        macs3 hmmratac --input FILE [FILE ...] [--input FILE] --out NEW
          [--format BAMPE|BEDPE] [--name NAME] [--macs3 EXECUTABLE] [--timeout-seconds N]
        MACS3 3.0.3 calls accessible chromatin regions in paired-end ATAC-seq.
        BAMPE (default) takes paired fragment alignments; BEDPE takes three tab-separated
        columns (chromosome, fragment left, fragment right), with zero-based half-open positions.
        Use the same format and assembly for pooled files. BEDPE may be gzip-compressed.
        Single-cell FRAG input and barcode filters are unavailable in this release.
        Fragment options: --remove-dup --blacklist BED --pileup-short --no-fragem
          --means SHORT MONO DI TRI --stddevs SHORT MONO DI TRI --min-frag-p P
        Training: --lower INTEGER --upper INTEGER --maxTrain N --training-flanking BP
          --training BED --hmm-type gaussian|poisson --binsize BP --randomSeed N
          --modelonly (stop after training) or --model FILE.json (apply a saved model).
        Decoding: --prescan-cutoff NUMBER --minlen BP --decoding-steps N
        Diagnostics: --cutoff-analysis-only --cutoff-analysis-max N --cutoff-analysis-steps N
          --save-digested --save-training-data --save-states --save-likelihoods --buffer-size N
          --verbose 0..3. Unspecified scientific options use the source release's defaults.
        A full run writes NAME_accessible_regions.narrowPeak. Training writes NAME_model.json.
        A cutoff-only run writes NAME_cutoff_analysis.tsv. NAME defaults to NA. Original
        diagnostics and outputs, manifest.yaml, upstream.log and analysis-status.json are retained.
        Exit 0 includes successful empty peak calls with a warning. Exit 3 skips an unavailable
        runtime or input. Exit 2 reports invalid data, failed fitting or incomplete results.
        Read WARNINGS.md for recovery. The engine is the MACS3 Python/Cython implementation.
        """ + SETUP + "\n";
    private static final Set<String> FLAGS = Set.of("no-fragem", "remove-dup", "pileup-short",
            "save-digested", "save-training-data", "save-states", "save-likelihoods", "modelonly",
            "cutoff-analysis-only");
    private static final Set<String> SINGLE = Set.of("format", "name", "out", "macs3", "timeout-seconds",
            "model", "training", "blacklist", "hmm-type", "binsize", "lower", "upper", "minlen",
            "maxTrain", "training-flanking", "randomSeed", "decoding-steps", "prescan-cutoff",
            "min-frag-p", "cutoff-analysis-max", "cutoff-analysis-steps", "buffer-size", "verbose");
    private static final Set<String> FILES = Set.of("input","model","training","blacklist");
    private record Options(List<String> inputs, Map<String,String> values) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help") || List.of(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            Options parsed = parse(args);
            return VariantScoreAnalysis.execute("MACS3","hmmratac",parsed.values,out,err,
                    (work,manifest,warnings)->analyze(parsed,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See macs3 hmmratac --help.");
            return 2;
        }
    }

    private static Options parse(String[] args) {
        List<String> inputs = new ArrayList<>();
        Map<String,String> values = new LinkedHashMap<>();
        for (int i=0; i<args.length; i++) {
            String arg=args[i];
            if (!arg.startsWith("--")) throw new IllegalArgumentException("Unexpected argument " + arg);
            String key=arg.substring(2);
            if (key.equals("input")) {
                int first=i;
                while (i+1<args.length && !args[i+1].startsWith("--")) inputs.add(args[++i]);
                if (first==i) throw new IllegalArgumentException("--input needs at least one file");
                continue;
            }
            if (values.containsKey(key)) throw new IllegalArgumentException("Duplicate option " + arg);
            if (FLAGS.contains(key)) { values.put(key,"true"); continue; }
            int count = key.equals("means") || key.equals("stddevs") ? 4 : 1;
            if (count==1 && !SINGLE.contains(key)) throw new IllegalArgumentException("Unknown option " + arg);
            List<String> parts = new ArrayList<>(count);
            for (int j=0; j<count; j++) {
                if (++i>=args.length || args[i].startsWith("--") || args[i].isBlank())
                    throw new IllegalArgumentException(arg+" requires "+count+" value(s)");
                parts.add(args[i]);
            }
            values.put(key,String.join(" ",parts));
        }
        return new Options(inputs, values);
    }

    private static void validate(Map<String,String> o) {
        String format=o.getOrDefault("format","BAMPE");
        if (!Set.of("BAMPE","BEDPE").contains(format))
            throw new IllegalArgumentException("MACS3 3.0.3 hmmratac accepts BAMPE or three-column BEDPE. "
                    + "For single-cell material, explicitly select barcodes and account for fragment multiplicity before preparing bulk fragments");
        if (!o.getOrDefault("name","NA").matches("[A-Za-z0-9][A-Za-z0-9._-]*"))
            throw new IllegalArgumentException("--name must be a file prefix using letters, digits, periods, underscores or hyphens");
        if (!Set.of("gaussian","poisson").contains(o.getOrDefault("hmm-type","gaussian")))
            throw new IllegalArgumentException("--hmm-type must be gaussian or poisson");
        if (o.containsKey("modelonly") && o.containsKey("cutoff-analysis-only"))
            throw new IllegalArgumentException("Choose one early stop mode");
        if (o.containsKey("model") && (o.containsKey("modelonly") || o.containsKey("training")))
            throw new IllegalArgumentException("Use either a saved --model or model training");
        for (String key : List.of("binsize","maxTrain","decoding-steps","buffer-size","cutoff-analysis-max",
                "cutoff-analysis-steps","timeout-seconds"))
            FollowupSupport.integer(o,key,1,1,Integer.MAX_VALUE);
        for (String key : List.of("minlen","training-flanking"))
            FollowupSupport.integer(o,key,0,0,Integer.MAX_VALUE);
        int lower=FollowupSupport.integer(o,"lower",10,0,Integer.MAX_VALUE);
        if (lower>FollowupSupport.integer(o,"upper",20,0,Integer.MAX_VALUE))
            throw new IllegalArgumentException("Set --lower at or below --upper");
        long seed=Long.parseLong(o.getOrDefault("randomSeed","10151"));
        if (seed<0 || seed>4294967295L) throw new IllegalArgumentException("--randomSeed must be in 0..4294967295");
        FollowupSupport.integer(o,"verbose",2,0,3);
        if (FollowupSupport.number(o,"prescan-cutoff",1.2)<=1) throw new IllegalArgumentException("--prescan-cutoff must exceed 1");
        double p=FollowupSupport.number(o,"min-frag-p",0.001);
        if (p<=0 || p>=1) throw new IllegalArgumentException("--min-frag-p must be between 0 and 1, exclusively");
        for (String key : List.of("means","stddevs")) if (o.containsKey(key))
            for (String unit:o.get(key).split(" ")) {
                double v=Double.parseDouble(unit);
                if (!Double.isFinite(v) || v<0 || (key.equals("stddevs") && v==0))
                    throw new IllegalArgumentException("Supply four finite "+(key.equals("means")?"nonnegative":"positive")+" --"+key+" values");
            }
    }

    private static Path file(String value, String option) throws IOException {
        Path p=Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable --"+option+" file "+p);
        if (Files.size(p)==0) throw new IOException("Empty --"+option+" file "+p);
        return p;
    }
    private static void checkBedpe(Path p) throws IOException {
        try (BufferedInputStream in=new BufferedInputStream(Files.newInputStream(p))) {
            in.mark(2);
            boolean gzip=in.read()==0x1f && in.read()==0x8b;
            in.reset();
            try (BufferedReader r=new BufferedReader(new InputStreamReader(gzip?new GZIPInputStream(in):in,StandardCharsets.UTF_8))) {
                boolean data=false;
                String line;
                long n=0;
                while ((line=r.readLine())!=null) {
                    n++;
                    if (!data && (line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser "))) continue;
                    String[] f=line.split("\t",-1);
                    if (f.length!=3 || f[0].isBlank()) throw new IOException("Expected three tab-separated MACS fragment columns at "+p+":"+n
                            +". Convert paired alignments or prepare bulk fragments; BEDTools BEDPE and single-cell FRAG have different columns");
                    try {
                        int left=Integer.parseInt(f[1]), right=Integer.parseInt(f[2]);
                        if (left<0 || right<=left) throw new NumberFormatException();
                    } catch (NumberFormatException ex) { throw new IOException("Invalid zero-based fragment interval at "+p+":"+n); }
                    data=true;
                }
                if (!data) throw new IOException("No fragments in "+p);
            }
        }
    }
    private record Stamp(long size, java.nio.file.attribute.FileTime modified, Object key) {
        static Stamp read(Path p)throws IOException {
            var a=Files.readAttributes(p,BasicFileAttributes.class);
            return new Stamp(a.size(),a.lastModifiedTime(),a.fileKey());
        }
    }
    private static void analyze(Options parsed, Path work, Map<String,Object> manifest,List<String> warnings) throws Exception {
        Map<String,String> o=parsed.values;
        validate(o);
        if (parsed.inputs.isEmpty()) throw new IllegalArgumentException("Supply at least one fragment file with --input");
        String format=o.getOrDefault("format","BAMPE"), name=o.getOrDefault("name","NA");
        Map<Path,Stamp> stamps=new LinkedHashMap<>();
        Map<String,String> hashes=new LinkedHashMap<>();
        List<String> inputs=new ArrayList<>(), opts=new ArrayList<>();
        for (String i:parsed.inputs) inputs.add(file(i,"input").toString());
        for (String k:FILES) if (!k.equals("input") && o.containsKey(k)) file(o.get(k),k);
        String executable=FollowupSupport.executable(o.getOrDefault("macs3",System.getenv().getOrDefault("MACS3_EXECUTABLE","macs3")));
        Path version=work.getParent().resolve("version.log"), log=work.getParent().resolve("upstream.log");
        int rc=invoke(List.of(executable,"--version"),work,version,30);
        String observed=Files.readString(version).strip();
        if (rc!=0 || !observed.equals("macs3 3.0.3"))
            throw new VariantScoreAnalysis.Unavailable("Expected macs3 3.0.3, observed "+observed+". "+SETUP);
        manifest.put("engine","MACS3 3.0.3 hmmratac");
        manifest.put("pooled_inputs",inputs);
        String mode=o.containsKey("cutoff-analysis-only")?"cutoff-only":o.containsKey("modelonly")?"train-only":
                o.containsKey("model")?"apply-model":"train-and-call";
        manifest.put("mode",mode);
        if (o.containsKey("model") && (o.containsKey("binsize") || o.containsKey("hmm-type") || o.containsKey("save-training-data")))
            warnings.add("MACS3 uses the saved model's binsize and emission type and skips training data during model application.");
        if (!mode.equals("cutoff-only") && o.containsKey("cutoff-analysis-steps"))
            warnings.add("In release 3.0.3, --cutoff-analysis-steps applies to --cutoff-analysis-only. The automatic training report uses the release default.");
        if ((mode.equals("train-only") || mode.equals("cutoff-only")) && (o.containsKey("save-states") || o.containsKey("save-likelihoods")))
            warnings.add("The requested early stop precedes decoding. Run the full workflow to generate states or likelihood tracks.");
        List<String> cmd=new ArrayList<>(List.of(executable,"hmmratac","--input"));
        cmd.addAll(inputs);
        for (var entry:o.entrySet()) {
            String k=entry.getKey(), val=entry.getValue();
            if (Set.of("out","macs3","timeout-seconds").contains(k)) continue;
            opts.add("--"+k);
            if (FLAGS.contains(k)) continue;
            if (FILES.contains(k)) opts.add(file(val,k).toString());
            else if (Set.of("means","stddevs").contains(k)) opts.addAll(List.of(val.split(" ")));
            else opts.add(val);
        }
        cmd.addAll(opts);
        cmd.addAll(List.of("--outdir","."));
        manifest.put("argv",cmd);
        LinkedHashSet<Path> all=new LinkedHashSet<>();
        for (String i:inputs) all.add(Path.of(i));
        for (String k:FILES) if (!k.equals("input") && o.containsKey(k)) all.add(file(o.get(k),k));
        for (Path p:all) {stamps.put(p,Stamp.read(p));hashes.put(p.toString(),FollowupSupport.hash(p));}
        manifest.put("input_sha256",hashes);
        for (Path p:inputs.stream().map(Path::of).distinct().toList()) {
            if (format.equals("BEDPE")) checkBedpe(p);
            else try (var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(p)) {
                if (reader.type()!=SamReader.Type.BAM_TYPE && reader.type()!=SamReader.Type.BAM_CSI_TYPE)
                    throw new IOException("Supply BAM paired-end alignments for --format BAMPE: "+p);
            }
        }
        rc=invoke(cmd,work,log,FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE));
        manifest.put("upstream_exit_code",rc);
        for (var entry:stamps.entrySet())
            if (!entry.getValue().equals(Stamp.read(entry.getKey()))) throw new IOException("Input changed during analysis: "+entry.getKey());
        try {
            diagnose(log,rc,mode,warnings);
        } catch (IOException failure) {
            Path cutoff=work.resolve(name+"_cutoff_analysis.tsv");
            if (!mode.equals("cutoff-only") && Files.isRegularFile(cutoff)) {
                try {
                    long rows=cutoffRows(cutoff);
                    Path diagnostics=Files.createDirectory(work.getParent().resolve("diagnostics"));
                    Files.move(cutoff,diagnostics.resolve(cutoff.getFileName()));
                    warnings.add("The completed cutoff report with "+rows+" rows is available at diagnostics/"+cutoff.getFileName()+". Use it to choose training bounds.");
                } catch (IOException | IllegalArgumentException incomplete) {
                    warnings.add("A complete training cutoff report could not be recovered. Rerun --cutoff-analysis-only to a new directory.");
                }
            }
            throw failure;
        }
        if (mode.equals("cutoff-only")) {
            long rows=cutoffRows(require(work,name,"cutoff_analysis.tsv"));
            manifest.put("cutoff_rows",rows);
            if (rows==0) warnings.add("No cutoff yielded qualifying intervals. Inspect fragment coverage before choosing cutoffs.");
        } else {
            if (!o.containsKey("model")) {
                checkModel(require(work,name,"model.json"));
            }
            if (!mode.equals("train-only")) {
                long peaks=countPeaks(require(work,name,"accessible_regions.narrowPeak"),warnings);
                manifest.put("peak_count",peaks);
                if (peaks==0) warnings.add("MACS3 produced zero accessible peaks. Inspect candidate regions, state assignments, coverage and --minlen.");
                if (o.containsKey("save-states")) require(work,name,"states.bed");
                if (o.containsKey("save-likelihoods")) for (String type:List.of("bg","nuc","open")) require(work,name,type+".bdg");
            }
            if (!o.containsKey("model") && o.containsKey("save-training-data")) {
                require(work,name,"training_data.txt"); require(work,name,"training_lengths.txt");
                if (!o.containsKey("training")) require(work,name,"training_regions.bed");
            }
        }
        if (o.containsKey("save-digested"))
            for (String type:List.of("short","mono","di","tri")) require(work,name,"digested_"+type+".bdg");
    }
    private static long countPeaks(Path path,List<String> warnings) throws IOException {
        try (BufferedReader r=Files.newBufferedReader(path)) {
            String line; long count=0, wrapped=0;
            while ((line=r.readLine())!=null) {
                if (line.startsWith("track ") || line.startsWith("#") || line.isBlank()) continue;
                String[] f=line.split("\t",-1);
                if (f.length!=10 || f[0].isBlank()) throw new IOException("Invalid ten-column narrowPeak row "+(count+1));
                long start=Long.parseLong(f[1]), end=Long.parseLong(f[2]), summit=Long.parseLong(f[9]);
                if (summit < -1 && end>Integer.MAX_VALUE/2) wrapped++;
                else if (summit < -1 || summit>=end-start) throw new IOException("Invalid summit offset in row "+(count+1));
                if (start<0 || end<=start)
                    throw new IOException("Invalid accessible peak coordinates in row "+(count+1));
                for (int col:new int[]{4,6,7,8}) if (!Double.isFinite(Double.parseDouble(f[col])))
                    throw new IOException("Nonfinite score in narrowPeak row "+(count+1));
                count++;
            }
            if (wrapped>0) warnings.add("MACS3 reported signed 32-bit midpoint overflow for "+wrapped+" peak summit offsets on long contigs. Treat those offsets as unavailable.");
            return count;
        }
    }

    private static void modelValues(com.google.gson.JsonElement value,String key) throws IOException {
        if (value.isJsonArray()) {
            if (value.getAsJsonArray().isEmpty()) throw new IOException("Empty HMM parameter in "+key);
            for (var element:value.getAsJsonArray()) modelValues(element,key);
        } else if (!value.isJsonPrimitive() || !value.getAsJsonPrimitive().isNumber() || !Double.isFinite(value.getAsDouble())) {
            throw new IOException("Nonfinite or malformed fitted HMM parameter in "+key+". Check training depth and the original fit log");
        }
    }
    private static void checkModel(Path path) throws IOException {
        JsonObject m=JsonParser.parseString(Files.readString(path)).getAsJsonObject();
        String type=m.get("hmm_type").getAsString();
        List<String> params=new ArrayList<>(List.of("startprob","transmat","hmm_binsize","i_open_region","i_background_region","i_nucleosomal_region"));
        if (type.equals("gaussian")) params.addAll(List.of("means","covars"));
        else if (type.equals("poisson")) params.add("lambdas");
        else throw new IOException("Unknown fitted HMM type "+type);
        for (String key:params) {
            if (!m.has(key)) throw new IOException("Missing fitted HMM parameter "+key);
            modelValues(m.get(key),key);
        }
    }

    private static Path require(Path dir,String name,String suffix) throws IOException {
        Path p=dir.resolve(name+"_"+suffix);
        if (!Files.isRegularFile(p)) throw new IOException("Missing expected MACS3 output "+p.getFileName()+". Inspect upstream.log");
        return p;
    }
    static long cutoffRows(Path p)throws IOException {
        try (BufferedReader reader=Files.newBufferedReader(p)) {
            if (!"score\tnpeaks\tlpeaks\tavelpeak".equals(reader.readLine())) throw new IOException("Invalid cutoff report header");
            long rows=0;
            String line;
            while ((line=reader.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length!=4 || !Double.isFinite(Double.parseDouble(f[0])) || Long.parseLong(f[1])<1
                        || Long.parseLong(f[2])<1 || !Double.isFinite(Double.parseDouble(f[3])))
                    throw new IOException("Invalid cutoff report row "+(rows+2));
                rows++;
            }
            return rows;
        }
    }
    private static int invoke(List<String> cmd,Path work,Path log,int timeout)throws Exception {
        Process p;
        try {
            p=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Cannot run "+cmd.get(0)+". "+SETUP); }
        try {
            p.getOutputStream().close();
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("MACS3 timed out. Check disk/memory or increase --timeout-seconds");
            return p.exitValue();
        } finally {
            if (p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly();
                p.waitFor(10,TimeUnit.SECONDS);
            }
        }
    }
    private static void diagnose(Path log,int rc,String mode,List<String> warnings)throws IOException {
        boolean dependency=false, traceback=false, convergence=false;
        ArrayDeque<String> tail=new ArrayDeque<>();
        try (BufferedReader reader=Files.newBufferedReader(log)) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (line.isBlank()) continue;
                dependency |= line.contains("ModuleNotFoundError:") || line.contains("ImportError:") || line.contains("error while loading shared libraries:");
                traceback |= line.startsWith("Traceback (most recent call last)");
                convergence |= line.contains("HMM converged: False") || line.contains("Model is not converging");
                if (tail.size()==4) tail.removeFirst();
                tail.addLast(line);
            }
        }
        String msg=String.join(" ",tail);
        if (rc!=0 && dependency) throw new VariantScoreAnalysis.Unavailable("MACS3 dependency failed to load: "+msg+". "+SETUP);
        if (traceback || (rc!=0 && !(rc==1 && mode.equals("cutoff-only"))))
            throw new IOException("MACS3 exit "+rc+". "+msg+". Inspect upstream.log. Check input format and coverage; use --cutoff-analysis-only to review cutoffs or supply representative --training BED regions");
        if (convergence) warnings.add("MACS3 reported incomplete model convergence. Inspect upstream.log and fitted parameters before interpreting results.");
    }
}
