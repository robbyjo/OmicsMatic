/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Private, version-checked execution of the hapROH 0.70 male X contamination estimator. */
final class HapconOriginal {
    private HapconOriginal() {}
    static final String HELP = """
            hapcon estimate-original (--bam FILE | --mpileup FILE[.gz] | --bamtable FILE[.gz])
                --reference chrX.hdf5 --meta meta_df_all.csv --out NEW [--iid sample]
                [--python ENV/bin/python] [--contaminants CEU|OOA|ALL|CSV] [--exclude AFR|NONE|CSV]
                [--initial 0.025] [--jump 300] [--miscopy 0.001] [--mapq 30] [--baseq 30]
                [--lowmem false] [--timeout-seconds 86400]
            Use an indexed male human X BAM containing contig X, or a single-sample X-only
            text input. Generate mpileup without -f so bases are explicit. BamTable is
            headerless CHROM POS A C G T. The reference and its metadata must agree in sample order.
            Results include estimate.tsv, the original six-decimal report and target.hdf5
            with the actual observed read counts. Supply a source-matched hapROH 0.70 Python
            using --python or OMICSMATIC_HAPROH_PYTHON. See docs/literature/hapcon/ORIGINAL.md.
            """;
    private static final Set<String> OPTIONS = Set.of("bam","mpileup","bamtable","reference","meta","out","iid",
            "python","contaminants","exclude","initial","jump","miscopy","mapq","baseq","lowmem","timeout-seconds");
    private static final String RUNTIME = "Install the hapROH 0.70 environment with tools/literature/haproh/install_runtime.sh and set --python or OMICSMATIC_HAPROH_PYTHON";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opt = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("hapCon", "estimate-original", opt, out, err,
                    (work,record,warnings) -> execute(opt,work,record,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See hapcon estimate-original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> opt, Path work, Map<String,Object> record, List<String> warnings) throws Exception {
        var sources = List.of("bam","mpileup","bamtable").stream().filter(opt::containsKey).toList();
        if (sources.size() != 1) throw new IOException("Choose exactly one of --bam, --mpileup and --bamtable");
        String mode = sources.get(0);
        if (!mode.equals("bam") && (opt.containsKey("baseq") || opt.containsKey("mapq")))
            throw new IOException("--mapq and --baseq are BAM filters. Apply these filters when generating the input text");
        String iid = opt.getOrDefault("iid","sample");
        if (!iid.matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,49}"))
            throw new IOException("--iid must be a safe sample identifier of 1–50 ASCII characters");
        String con=opt.getOrDefault("contaminants","CEU"), excluded=opt.getOrDefault("exclude","AFR");
        for (var labels : List.of(con,excluded))
            if (!labels.matches("[A-Za-z0-9_.-]+(,[A-Za-z0-9_.-]+)*"))
                throw new IOException("Supply comma-separated population codes without whitespace");
        double initial = FollowupSupport.number(opt,"initial",.025), jump = FollowupSupport.number(opt,"jump",300);
        double miscopy = FollowupSupport.number(opt,"miscopy",.001);
        if (!(initial>=0 && initial<=.5 && jump>0 && Double.isFinite(jump) && miscopy>=0 && miscopy<=1))
            throw new IOException("Require --initial in [0,0.5], positive finite --jump and --miscopy in [0,1]");
        int mapq=FollowupSupport.integer(opt,"mapq",30,0,255), baseq=FollowupSupport.integer(opt,"baseq",30,0,255);
        int timeout=FollowupSupport.integer(opt,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        boolean lowmem=FollowupSupport.bool(opt,"lowmem",false);
        Path input=file(opt,mode), ref=file(opt,"reference"), meta=file(opt,"meta");
        var hashes = new LinkedHashMap<String,String>();
        for (Path p : List.of(input,ref,meta)) hashes.put(p.toString(),FollowupSupport.hash(p));
        if (mode.equals("bam")) {
            Path index=Path.of(input+".bai");
            if (!Files.isRegularFile(index)) throw new VariantScoreAnalysis.Unavailable("Run samtools index on the coordinate-sorted BAM and provide " + index);
            hashes.put(index.toString(),FollowupSupport.hash(index));
        } else validateText(input,mode);
        record.put("scientific_input_sha256",hashes);
        record.put("upstream_version","hapROH 0.70, hapCon_chrom_BFGS");
        String python=opt.getOrDefault("python",System.getenv().getOrDefault("OMICSMATIC_HAPROH_PYTHON","python3"));
        if (python.contains("/") || python.contains("\\")) python=Path.of(python).toAbsolutePath().normalize().toString();
        Path root=work.getParent(), scratch=Files.createTempDirectory(root,".hapcon-launch-");
        try {
            for (String resource : List.of("hapcon/original.py","haproh/call_original.py","haproh/source-files.json")) {
                try (var bytes=HapconOriginal.class.getResourceAsStream("/org/jlinalg/omics/"+resource)) {
                    if (bytes==null) throw new IOException("Rebuild OmicsMatic with its hapCon source-verification resources");
                    Files.copy(bytes,scratch.resolve(Path.of(resource).getFileName()));
                }
            }
            Path target=input;
            if (!mode.equals("bam") && input.toString().endsWith(".gz")) {
                target=scratch.resolve(mode.equals("mpileup") ? "reads.mpileup" : "reads.BamTable");
                try (var in=new GZIPInputStream(Files.newInputStream(input))) { Files.copy(in,target); }
            }
            var params=new ArrayList<>(List.of("--"+mode,target.toString(),"--reference",ref.toString(),"--meta",meta.toString(),
                    "--iid",iid,"--contaminants",con,"--exclude",excluded,"--initial",String.valueOf(initial),"--jump",String.valueOf(jump),
                    "--miscopy",String.valueOf(miscopy),"--mapq",String.valueOf(mapq),"--baseq",String.valueOf(baseq)));
            if (lowmem) params.add("--lowmem");
            var recorded=new ArrayList<>(params);
            recorded.set(1,input.toString());
            record.put("effective_arguments",recorded);
            var cmd=new ArrayList<>(List.of(python,"-I","-B",scratch.resolve("original.py").toString()));
            cmd.addAll(params);
            var builder=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(root.resolve("original.log").toFile());
            builder.environment().put("MPLCONFIGDIR",scratch.toString());
            for (String k:List.of("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"))
                builder.environment().put(k,"1");
            Process child;
            try { child=builder.start(); }
            catch (IOException e) { throw new VariantScoreAnalysis.Unavailable(RUNTIME + ". " + e.getMessage()); }
            try {
                if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("hapCon timed out. Check original.log and --timeout-seconds");
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly();
                    child.waitFor(10,TimeUnit.SECONDS);
                }
            }
            int exit=child.exitValue();
            record.put("upstream_process_exit",exit);
            Path profile=work.resolve("runtime.txt");
            if (Files.exists(profile)) Files.move(profile,root.resolve("runtime.txt"));
            Path missing=work.resolve("prerequisite.txt");
            if (exit==3 && Files.isRegularFile(missing))
                throw new VariantScoreAnalysis.Unavailable(Files.readString(missing).strip() + ". " + RUNTIME);
            if (exit!=0 || !Files.isRegularFile(work.resolve("estimate.tsv")) || !Files.isRegularFile(work.resolve(iid+".hapCon.txt"))
                    || !Files.isRegularFile(work.resolve("target.hdf5")))
                throw new IOException("hapCon returned incomplete results (exit " + exit + "). Inspect original.log; check the X panel, sample metadata order and usable read depth");
            Path messages=work.resolve("fit-warnings.txt");
            warnings.addAll(Files.readAllLines(messages).stream().filter(s->!s.isBlank()).toList());
            Files.delete(messages);
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    private static Path file(Map<String,String> opt,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(opt,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Restore the --"+key+" file at "+p);
        if (Files.size(p)==0) throw new IOException("Empty --"+key+" file: "+p);
        return p;
    }

    static void validateText(Path path, String mode) throws IOException {
        boolean table=mode.equals("bamtable");
        long last=0, line=0;
        try (var input=FollowupSupport.textReader(path)) {
            for (String text; (text=input.readLine())!=null;) {
                line++;
                String[] a=text.trim().split("\\s+");
                if (a.length<4 || !Set.of("X","chrX").contains(a[0]))
                    throw new IOException("Expected X-only single-sample input at line " + line + ". Extract the male human X chromosome");
                try {
                    long position=Long.parseLong(a[1]);
                    if (position<=last) throw new IOException("Duplicate or unordered position at line " + line);
                    last=position;
                    if (table) {
                        if (a.length!=6) throw new IOException("BamTable requires CHROM POS A C G T at line "+line);
                        for (int k=2;k<6;k++) if (Integer.parseInt(a[k])<0) throw new NumberFormatException();
                    } else {
                        int depth=Integer.parseInt(a[3]);
                        if (depth<0 || !(a.length==6 || (depth==0 && a.length==4)))
                            throw new IOException("Expected single-sample samtools mpileup at line "+line);
                        if (depth>0 && a[4].replaceAll("\\^.", "").matches(".*[.,].*"))
                            throw new IOException("Reference-match symbols in mpileup at line "+line+". Regenerate without -f to emit explicit A/C/G/T bases for hapCon 0.70");
                    }
                } catch (NumberFormatException e) {
                    throw new IOException("Invalid position or read count at line " + line);
                }
            }
        }
        if (line==0) throw new IOException("Empty X read table");
    }
}
