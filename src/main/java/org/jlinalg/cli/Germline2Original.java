/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteOrder;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Executes the GERMLINE2 v1.0 caller and its native binary decoder. */
final class Germline2Original {
    private Germline2Original() {}
    private static final String G2_SHA = "c70e89cee268b295cfdd53a435269a4dc61de691848c38d5d18d600f4606af42";
    private static final String PARSER_SHA = "643b3adc2c90f26f4e6e0e9a42262b46f7e292b6bf2d801b5817ebbbdeac170d";
    private static final String INSTALL = "Run tools/literature/germline2/install_original.py on Linux x86-64, then supply --g2 PATH and, for binary output, --parser PATH.";
    private static final Set<String> OPTIONS = Set.of("haps","sample","map","out","min-cm","gaps","maf","dynamic","skip","haploid","binary","g2","parser","timeout-seconds");
    private static final String HELP = """
            germline2 original --haps FILE --sample FILE --map FILE --out NEW [--g2 PATH]
              [--min-cm 1] [--gaps 1] [--maf 0] [--dynamic 0] [--skip 0] [--haploid true|false]
              [--binary true|false] [--parser PATH] [--timeout-seconds 3600]
            Run GERMLINE2 v1.0 on phased Oxford haplotypes for one chromosome and a compatible map.
            segments.match preserves raw calls. segments.tsv has named columns. In binary mode the original
            .bmatch, .bsid and .bmid files are retained. See WARNINGS.md for recovery instructions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("-h","--help","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("GERMLINE2","original",opts,out,err,
                    (dir,manifest,warnings)->execute(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See germline2 original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        double cm=FollowupSupport.number(opts,"min-cm",1);
        double maf=FollowupSupport.number(opts,"maf",0);
        double skip=FollowupSupport.number(opts,"skip",0);
        if (!Double.isFinite(cm) || cm<0 || !(maf>=0 && maf<=.5) || !(skip>=0 && skip<=1))
            throw new IOException("Supply finite --min-cm >=0, --maf in [0,0.5], and --skip in [0,1]");
        int gaps=FollowupSupport.integer(opts,"gaps",1,0,Integer.MAX_VALUE);
        int dynamic=FollowupSupport.integer(opts,"dynamic",0,0,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
        boolean haploid=FollowupSupport.bool(opts,"haploid",false);
        boolean binary=FollowupSupport.bool(opts,"binary",false);
        if (!binary && opts.containsKey("parser")) throw new IOException("--parser requires --binary true");
        var inputs=new LinkedHashMap<String,Path>();
        var hashes=new LinkedHashMap<String,String>();
        for (String key : List.of("haps","sample","map")) {
            Path file=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" input "+file);
            inputs.put(key,file);
        }
        inputs.put("g2", executable(opts.getOrDefault("g2","g2")));
        if (binary) inputs.put("parser",executable(opts.getOrDefault("parser","parse_bmatch")));
        for (var entry : inputs.entrySet()) hashes.put(entry.getKey(),FollowupSupport.hash(entry.getValue()));
        if (!G2_SHA.equals(hashes.get("g2")) || binary && !PARSER_SHA.equals(hashes.get("parser")))
            warnings.add("Executable bytes differ from the tagged Linux x86-64 distribution. Confirm the build used GERMLINE2 v1.0 and review the recorded executable hashes.");
        Path work=Files.createDirectory(dir.resolve("original-inputs")).toAbsolutePath();
        Path haps=plain(inputs.get("haps"),work.resolve("data.haps"));
        Path sample=plain(inputs.get("sample"),work.resolve("data.sample"));
        Path map=plain(inputs.get("map"),work.resolve("data.map"));
        Germline2Input.validate(haps,sample,map);
        long people;
        try (var lines=Files.lines(sample)) { people=lines.count()-2; }
        if (people*(haploid?2L:1L)>65536)
            throw new IOException("GERMLINE2 v1.0 can overflow its 32-bit pair key at this cohort size. Use a caller with validated wider sample-pair keys.");
        Path raw=dir.resolve("segments.match");
        var command=new ArrayList<>(List.of(inputs.get("g2").toString(),"-m",Double.toString(cm),"-g",Integer.toString(gaps),
                "-f",Double.toString(maf),"-s",Double.toString(skip),"-d",Integer.toString(dynamic)));
        if (haploid) command.add("-h");
        if (binary) command.add("-b");
        command.addAll(List.of(haps.toString(),sample.toString(),map.toString(),(binary ? dir.resolve("segments") : raw).toAbsolutePath().toString()));
        launch(command,dir.resolve("g2-options.log"),dir.resolve("g2.log"),timeout);
        if (!Files.readString(dir.resolve("g2-options.log")).contains("Dynamic hash seed cutoff"))
            throw new IOException("Configured g2 omitted the GERMLINE2 option record. "+INSTALL);
        long encoded=-1;
        if (binary) {
            Path pairs=dir.resolve("segments.bmatch"), markers=dir.resolve("segments.bmid"), samples=dir.resolve("segments.bsid");
            encoded=checkIndexes(pairs,markers,samples);
            launch(List.of(inputs.get("parser").toString(),pairs.toAbsolutePath().toString(),samples.toAbsolutePath().toString(),
                    markers.toAbsolutePath().toString()),raw,dir.resolve("parse-bmatch.log"),timeout);
            warnings.add("Original binary records omit the word and gap counts. parse_bmatch prints cM to two decimal places using its marker sidecar. Use text mode for word/gap counts and finer cM precision.");
        }
        long count=normalize(raw,dir.resolve("segments.tsv"),binary);
        if (binary && count!=encoded) throw new IOException("Decoded rows differ from the number of complete binary records.");
        if (count==0) warnings.add("GERMLINE2 returned zero segments. Check the chromosome, phased alleles, genetic map span and thresholds before interpreting this result.");
        for (var entry : inputs.entrySet())
            if (!FollowupSupport.hash(entry.getValue()).equals(hashes.get(entry.getKey()))) throw new IOException("Input changed during execution: "+entry.getKey());
        for (Path file : List.of(haps,sample,map)) if (file.getParent().equals(work)) Files.delete(file);
        Files.delete(work);
        manifest.put("source_commit","502d2bde29a0f747ecee86d667cfa24c423043a1");
        manifest.put("release","v1.0"); manifest.put("input_sha256",hashes);
        manifest.put("samples",people); manifest.put("segments",count);
        manifest.put("binary",binary); manifest.put("haploid",haploid);
        manifest.put("min_cm",cm); manifest.put("gaps",gaps); manifest.put("maf",maf);
        manifest.put("dynamic",dynamic); manifest.put("skip",skip);
    }

    private static Path executable(String name) throws IOException {
        if (name.contains("/") || name.contains("\\") || Path.of(name).isAbsolute()) {
            Path p=Path.of(name).toAbsolutePath().normalize();
            if (Files.isRegularFile(p) && Files.isExecutable(p)) return p;
        } else {
            for (String folder : System.getenv().getOrDefault("PATH","").split(java.util.regex.Pattern.quote(File.pathSeparator))) {
                if (folder.isBlank()) continue;
                Path p=Path.of(folder,name).toAbsolutePath().normalize();
                if (Files.isRegularFile(p) && Files.isExecutable(p)) return p;
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Cannot find executable "+name+". "+INSTALL);
    }

    private static Path plain(Path input, Path output) throws IOException {
        try (var probe=new BufferedInputStream(Files.newInputStream(input))) {
            probe.mark(2);
            if (probe.read()!=0x1f || probe.read()!=0x8b) return input;
            probe.reset();
            try (var unzip=new GZIPInputStream(probe)) { Files.copy(unzip,output); }
        }
        return output;
    }

    private static void launch(List<String> command, Path stdout, Path stderr, int timeout) throws Exception {
        Process proc;
        try { proc=new ProcessBuilder(command).redirectOutput(stdout.toFile()).redirectError(stderr.toFile()).start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Could not start "+command.get(0)+". "+INSTALL); }
        try {
            if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original program timed out. Check input size and --timeout-seconds.");
        } finally {
            if (proc.isAlive()) { OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly(); }
        }
        if (proc.exitValue()!=0) throw new IOException("Original "+Path.of(command.get(0)).getFileName()+" exited "+proc.exitValue()+". Check input layout, memory and runtime compatibility.");
    }

    static long checkIndexes(Path pairs, Path markers, Path samples) throws IOException {
        long nMarkers,nSamples;
        try (var lines=Files.lines(markers)) { nMarkers=lines.count(); }
        try (var lines=Files.lines(samples)) { nSamples=lines.count(); }
        long bytes=Files.size(pairs);
        if (bytes%16!=0) throw new IOException("Original .bmatch has an incomplete 16-byte record. Re-run text mode.");
        try (var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(pairs)))) {
            for (long row=0;row<bytes/16;row++) {
                for (int i=0;i<4;i++) {
                    int raw=in.readInt();
                    long ix=Integer.toUnsignedLong(ByteOrder.nativeOrder()==ByteOrder.LITTLE_ENDIAN ? Integer.reverseBytes(raw) : raw);
                    if (ix>=(i<2 ? nSamples : nMarkers)) throw new IOException("Original binary index outside its sidecar at row "+(row+1)+". Re-run text mode to preserve the upstream end-marker rule.");
                }
            }
        }
        return bytes/16;
    }

    static long normalize(Path raw, Path target, boolean binary) throws IOException {
        long rows=0;
        try (var in=Files.newBufferedReader(raw); var out=Files.newBufferedWriter(target)) {
            out.write("id1\tid2\tstart_bp\tend_bp\tlength_cm\twords\tgaps\n");
            for (String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (binary && f.length==9 && f[2].isEmpty() && f[5].isEmpty())
                    f=new String[]{f[1],f[4],f[6],f[7],f[8],"NA","NA"};
                else if (binary || f.length!=7) throw new IOException("Unexpected original output fields at segment "+(rows+1));
                if (f[0].isBlank() || f[1].isBlank() || Long.parseLong(f[2])>Long.parseLong(f[3])
                        || !Double.isFinite(Double.parseDouble(f[4]))) throw new IOException("Invalid segment "+(rows+1));
                out.write(String.join("\t",f)); out.newLine(); rows++;
            }
        }
        return rows;
    }
}
