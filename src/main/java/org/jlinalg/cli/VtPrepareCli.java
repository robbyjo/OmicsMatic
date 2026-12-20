/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

import static org.jlinalg.cli.FollowupSupport.*;

/** P247 human call-set preparation. Each stage has a separate status, input and output. */
public final class VtPrepareCli {
    private static final String HELP = """
            vt-prepare --vt PATH --bcftools PATH --tabix PATH --reference genome.fa
              --input calls.vcf[.gz] --call-set hprc|pangenie|locityper|other|1kgp --out NEW
              [--mode auto|aligned|simple] [--timeout SECONDS] [--vt-sha256 HEX]
            Use the original vt 0.57721, bcftools 1.21 and tabix 1.21. Supply executable
            paths. See the P247 guide for tested builds and independent hash verification.
            A plain FASTA and a VCF from the same assembly are required. Use a new
            private output directory with space for uncompressed processing.
            P247 skips 1KGP. Auto tries decompose_blocksub -a and retries without -a
            on a decomposition process error. Aligned and simple select a single mode.
            Check WARNINGS.md, analysis-status.json and vt.log before using prepared.vcf.gz.
            vt uniq can discard conflicting sample fields. Retain the original VCF.
            Missing prerequisites or excluded call sets return SKIP3. Invalid runs return FAIL2.
            """;
    // The 0.57721 tag carries an older version.h. Do not identify the release by that banner alone.
    private static final String UBUNTU_VT = "efa6e81ef96352a1bca1e491d98bbbd8ad02c3d35ca523fa5acdb8c6c92585a5";
    private static final String VCF = "prepared.vcf.gz";
    private static final Set<String> SETS = Set.of("hprc","pangenie","locityper","other","1kgp");
    private static final Set<String> MODES = Set.of("auto","aligned","simple");
    private final Map<String,String> options;
    private final Path dir, tmp;
    private final Map<String,Object> manifest;
    private final Map<String,Path> inputs = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();
    private final List<Map<String,Object>> commands = new ArrayList<>();
    private int timeout;
    private boolean upstreamWarning;

    private VtPrepareCli(Map<String,String> options, Path dir, Map<String,Object> manifest) throws IOException {
        this.options = options;
        this.dir = dir;
        this.manifest = manifest;
        tmp = Files.createTempDirectory(dir,"vt-");
    }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args,Set.of("vt","bcftools","tabix","reference","input",
                    "call-set","mode","timeout","vt-sha256","out"));
            int[] result = {2};
            externalTransaction(opts,"vt-prepare",(dir,meta) -> {
                var run = new VtPrepareCli(opts,dir,meta);
                result[0] = run.process();
                run.warnings.forEach(err::println);
            });
            out.println("Review WARNINGS.md and analysis-status.json. Keep the original calls and all diagnostics private.");
            return result[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + " Check vt-prepare --help and choose a new writable directory.");
            return 2;
        }
    }

    private static final class Skip extends IOException {
        private static final long serialVersionUID = 1L;
        Skip(String reason) { super(reason); }
    }

    private static void check(boolean test, String message) {
        if (!test) throw new IllegalArgumentException(message);
    }

    private int process() throws IOException {
        int exit;
        String status;
        manifest.put("stages",commands);
        try {
            long count = prepare();
            status = count == 0 ? "no_result" : "completed";
            exit = 0;
            if (count == 0) warnings.add("NO_RESULT. The indexed VCF contains no records. Check the input selection.");
            else warnings.add("Review the per-stage counts in manifest.yaml before using the indexed VCF with rtg-eval.");
        } catch (Skip e) {
            exit = 3;
            status = "skipped";
            warnings.add("SKIP3. ANALYSIS SKIPPED. " + e.getMessage());
        } catch (Exception e) {
            exit = 2;
            status = "failed";
            if (e instanceof InterruptedException) Thread.currentThread().interrupt();
            warnings.add("FAIL2. ANALYSIS FAILED. " + e.getMessage()
                    + " Review input formats, contigs, reference alleles, available disk space and vt.log if present.");
        } finally {
            // Only delete our private workspace. Publish outputs only after all checks pass.
            try (var all = Files.walk(tmp)) {
                for (Path file : all.sorted(Comparator.reverseOrder()).toList()) Files.deleteIfExists(file);
            }
        }
        if (exit != 0) {
            Files.deleteIfExists(dir.resolve(VCF));
            Files.deleteIfExists(dir.resolve(VCF+".tbi"));
        }
        if (upstreamWarning) warnings.add("UPSTREAM WARNING. Inspect vt.log for skipped records and format issues.");
        manifest.put("analysis_status",status);
        Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+exit+"}\n");
        Files.writeString(dir.resolve("WARNINGS.md"),"# vt preparation — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
        return exit;
    }

    private Path input(String key, boolean software) throws IOException {
        String value = options.getOrDefault(key,"");
        Path p = Path.of(value);
        if (value.isBlank() || !Files.isRegularFile(p) || !Files.isReadable(p) || software && !Files.isExecutable(p)) {
            throw new Skip("Supply --"+key+(software ? " with an executable path. Install only where permitted."
                    : " with a readable file path."));
        }
        Path path = p.toRealPath();
        inputs.put(key,path);
        return path;
    }

    private Map<String,String> hashes() throws IOException {
        var h = new LinkedHashMap<String,String>();
        for (var entry : inputs.entrySet()) h.put(entry.getKey(),hash(entry.getValue()));
        return h;
    }

    private long prepare() throws Exception {
        String set = required(options,"call-set").toLowerCase(Locale.ROOT);
        String mode = options.getOrDefault("mode","auto");
        check(SETS.contains(set),"Unknown --call-set.");
        check(MODES.contains(mode),"Choose --mode auto, aligned or simple.");
        timeout = integer(options,"timeout",3600,1,86400);
        if (set.equals("1kgp")) throw new Skip("The published P247 workflow leaves 1KGP undecomposed. Use the original 1KGP call set for that comparison.");
        String vt = input("vt",true).toString();
        String bc = input("bcftools",true).toString();
        String tabix = input("tabix",true).toString();
        Path ref = input("reference",false);
        Path vcf = input("input",false);
        var before = hashes();
        manifest.put("input_sha256",before);
        String expected = options.getOrDefault("vt-sha256",UBUNTU_VT);
        check(expected.matches("[0-9A-Fa-f]{64}") && expected.equalsIgnoreCase(before.get("vt")),
                "vt SHA-256 mismatch. Use the tested Ubuntu 0.57721 executable or --vt-sha256 with an independently verified release digest.");
        if (!UBUNTU_VT.equals(before.get("vt")))
            warnings.add("CUSTOM BUILD. Confirm the supplied digest belongs to vt release 0.57721. The version banner alone is ambiguous.");
        check(version("vt",vt).matches("vt v(0\\.5772-60f436c3|0\\.57721)"),"Use vt release 0.57721.");
        check(version("bcftools",bc).equals("bcftools 1.21"),"Use bcftools 1.21.");
        check(version("tabix",tabix).equals("tabix (htslib) 1.21"),"Use tabix from HTSlib 1.21.");

        // faidx may create .fai, and a VCF reader may discover a sibling header.
        Path fasta = Files.copy(ref,tmp.resolve("reference.fa"));
        try (var in = Files.newInputStream(fasta)) {
            check(in.read()=='>',"Supply an uncompressed FASTA beginning with >.");
        }
        boolean gzip;
        try (var in = Files.newInputStream(vcf)) { gzip = in.read()==31 && in.read()==139; }
        Path original = Files.copy(vcf,tmp.resolve(gzip ? "input.vcf.gz" : "input.vcf"));
        check(hash(original).equals(before.get("input")) && hash(fasta).equals(before.get("reference")),
                "An input changed while being staged. Use stable files.");
        long total = records(original);
        Path split = tmp.resolve("split.vcf");
        String stats = stage("split",null,split,bc,"norm","-m-any","-f",fasta.toString(),original.toString());
        check(total==numberIn(stats,"(?m)^Lines\\s+total/[^:]+:\\s*(\\d+)/"),"bcftools input count differs from the VCF.");
        long splitCount = records(split);
        check(splitCount>=total,"Unexpected loss of records during splitting.");
        Files.delete(original);

        Path decomposed = tmp.resolve("decomposed.vcf");
        boolean aligned = !mode.equals("simple");
        if (aligned) {
            int code = execute("aligned",split,decomposed,vt,"decompose_blocksub","-a","-");
            if (code != 0 && mode.equals("auto")) {
                warnings.add("ALIGNED DECOMPOSITION FAILED. Retried without -a. Inspect vt.log and review complex alleles.");
                aligned = false;
            } else check(code==0,"Aligned decomposition failed. See vt.log.");
        }
        if (!aligned) stage("simple",split,decomposed,vt,"decompose_blocksub","-");
        String method = aligned ? "aligned" : "simple";
        stats = stderr(method);
        check(numberIn(stats,"no\\. variants\\s*:\\s*(\\d+)")==splitCount,"vt did not process all split records.");
        long n = records(decomposed);
        check(n==numberIn(stats,"variants after decomposition\\s*:\\s*(\\d+)"),"Unexpected decomposition output count.");
        Files.delete(split);
        Path normalized = tmp.resolve("normalized.vcf");
        stats = stage("normalize",decomposed,normalized,vt,"normalize","-r",fasta.toString(),"-");
        check(n==numberIn(stats,"variants observed\\s*:\\s*(\\d+)")+numberIn(stats,"reference observed\\s*:\\s*(\\d+)")
                && n==records(normalized),"Normalization did not preserve all records.");
        Files.delete(decomposed);
        Path sorted = tmp.resolve("sorted.vcf");
        stage("sort",normalized,sorted,bc,"sort","-");
        Files.delete(normalized);
        Path result = tmp.resolve(VCF);
        stats = stage("uniq",sorted,null,vt,"uniq","-o",VCF,"-");
        long unique = records(result);
        check(n==numberIn(stats,"Total number of observed variants\\s+(\\d+)")
                && unique==numberIn(stats,"Total number of unique variants\\s+(\\d+)") && unique<=n,
                "Sorting or duplicate removal returned inconsistent counts.");
        if (n>unique) warnings.add("DUPLICATES REMOVED. vt uniq removed "+(n-unique)
                +" records. It can discard conflicting genotypes, quality and annotations. Inspect the original calls.");
        stage("index",null,null,tabix,"-p","vcf",VCF);
        Path tbi = tmp.resolve(VCF+".tbi");
        check(Files.size(tbi)>0,"Missing tabix index.");
        Path count = tmp.resolve("count.txt");
        stage("check-index",null,count,bc,"index","-n",VCF);
        check(Long.parseLong(Files.readString(count).strip())==unique,"Tabix index count differs from the prepared VCF.");
        check(before.equals(hashes()),"An input or runtime changed during analysis.");
        manifest.put("decomposition",method);
        manifest.put("record_counts",Map.of("input",total,"split",splitCount,"decomposed",n,"normalized",n,
                "unique",unique,"removed",n-unique));
        Files.move(result,dir.resolve(VCF));
        Files.move(tbi,dir.resolve(VCF+".tbi"));
        return unique;
    }

    private static long records(Path file) throws IOException {
        try (BufferedReader in = textReader(file)) {
            String line = in.readLine();
            check(line!=null && line.startsWith("##fileformat=VCFv"),"Expected VCF input with a fileformat header.");
            int columns = 0;
            long count = 0;
            while ((line=in.readLine())!=null) {
                if (columns==0 && line.startsWith("##")) continue;
                if (columns==0) {
                    check(line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"),"Expected a VCF column header.");
                    columns = fields(line);
                } else {
                    check(!line.startsWith("#") && fields(line)==columns,"Invalid VCF row "+(count+1)+".");
                    count++;
                }
            }
            check(columns>0,"Missing VCF column header.");
            return count;
        }
    }

    private static int fields(String line) {
        int n = 1;
        for (int i=line.indexOf('\t'); i>=0; i=line.indexOf('\t',i+1)) n++;
        return n;
    }

    private static long numberIn(String stats, String regex) {
        var match = Pattern.compile(regex).matcher(stats);
        check(match.find(),"Missing upstream record totals. Check the tool versions.");
        return Long.parseLong(match.group(1));
    }

    private String version(String name, String exe) throws Exception {
        String id = name+"-version";
        Path dest = tmp.resolve(id+".out");
        String banner = stage(id,null,dest,exe,"--version");
        if (Files.size(dest)>0) banner = Files.readString(dest);
        String first = banner.strip().lines().findFirst().orElse("");
        manifest.put(name+"_version",first);
        return first;
    }

    private String stage(String name, Path stdin, Path stdout, String... args) throws Exception {
        check(execute(name,stdin,stdout,args)==0,"Stage "+name+" failed. See vt.log.");
        return stderr(name);
    }

    private String stderr(String name) throws IOException {
        Path diagnostic = tmp.resolve(name+".err");
        check(Files.size(diagnostic)<=16*1024*1024,"Excessive diagnostics in "+name+". Inspect vt.log.");
        String text = Files.readString(diagnostic);
        check(!text.contains("[E::") && !text.contains("[ERROR]"),"Upstream data error in "+name+".");
        upstreamWarning |= text.contains("[W::") || text.toLowerCase(Locale.ROOT).contains("warning");
        return text;
    }

    private int execute(String name, Path stdin, Path stdout, String... args) throws Exception {
        var proc = new ProcessBuilder(args).directory(tmp.toFile());
        if (stdin!=null) proc.redirectInput(stdin.toFile());
        if (stdout!=null) proc.redirectOutput(stdout.toFile());
        else proc.redirectOutput(ProcessBuilder.Redirect.DISCARD);
        Path diagnostic = tmp.resolve(name+".err");
        proc.redirectError(diagnostic.toFile());
        var env = proc.environment();
        for (String key : List.of("BCFTOOLS_PLUGINS","HTS_PATH","REF_PATH","REF_CACHE")) env.remove(key);
        env.put("LC_ALL","C");
        env.put("TMPDIR",tmp.toString());
        env.put("OPENBLAS_NUM_THREADS","1");
        var entry = new LinkedHashMap<String,Object>();
        entry.put("stage",name);
        entry.put("argv",List.of(args));
        commands.add(entry);
        var child = proc.start();
        try {
            child.getOutputStream().close();
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) {
                entry.put("timeout_seconds",timeout);
                throw new IOException(name+" timed out. Review --timeout and available resources.");
            }
            entry.put("exit_code",child.exitValue());
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                child.destroyForcibly();
                child.waitFor();
            }
            try (var log = Files.newOutputStream(dir.resolve("vt.log"),StandardOpenOption.CREATE,StandardOpenOption.APPEND)) {
                log.write(("\n## "+name+"\n").getBytes(StandardCharsets.UTF_8));
                Files.copy(diagnostic,log);
            }
        }
    }
}
