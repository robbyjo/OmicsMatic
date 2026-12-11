/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Invokes Illumina's open-source DRAGMAP DNA indexer and aligner. */
final class DragenDragmap {
    private DragenDragmap() {}

    private static final String HELP = """
            dragen dragmap-index --fasta FASTA --out NEW [--executable PATH] [--threads N]
            dragen dragmap-align --reference HASH_DIRECTORY --read1 FASTQ [--read2 FASTQ] --out NEW
                  [--sample NAME] [--read-group ID] [--executable PATH] [--threads N] [--timeout-seconds N]
            Set --executable or DRAGMAP_EXECUTABLE to the original dragen-os 1.3.0 binary.
            Indexing writes NEW/index. Alignment accepts plain or gzipped FASTQ and writes NEW/alignment.sam.
            This DNA mapper produces alignments. Use a separately installed variant caller for germline calls.
            """;

    static int run(String mode, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        boolean build = mode.equals("dragmap-index");
        try {
            var allowed = build ? Set.of("fasta","executable","threads","timeout-seconds","out")
                    : Set.of("reference","read1","read2","sample","read-group","executable","threads","timeout-seconds","out");
            var opt = FollowupSupport.options(args, allowed);
            return VariantScoreAnalysis.execute("DRAGMAP", mode, opt, out, err,
                    (work, record, warnings) -> execute(build, opt, work, record));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See dragen " + mode + " --help.");
            return 2;
        }
    }

    private static void execute(boolean build, Map<String,String> opt, Path work, Map<String,Object> record) throws Exception {
        String exe = opt.getOrDefault("executable",System.getenv("DRAGMAP_EXECUTABLE"));
        if (exe == null || exe.isBlank()) exe = "dragen-os";
        exe = FollowupSupport.executable(exe);
        int threads = FollowupSupport.integer(opt,"threads",1,1,1024);
        int timeout = FollowupSupport.integer(opt,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path root = work.getParent(), versionLog = root.resolve("mapper-version.log");
        process(List.of(exe,"--version"), work, versionLog, 60);
        String version = Files.readString(versionLog).strip();
        if (!version.matches("(?is).*\\b(?:01\\.003\\.000|1\\.3\\.0)\\b.*"))
            throw new IOException("Supply the supported original DRAGMAP 1.3.0 dragen-os executable via --executable. Inspect mapper-version.log");
        record.put("mapper_version",version);
        record.put("threads",threads);
        var command = new ArrayList<String>();
        command.add(exe);
        if (build) {
            Path fasta = input(opt,"fasta");
            Path index = Files.createDirectory(work.resolve("index"));
            command.addAll(List.of("--build-hash-table","true","--ht-reference",fasta.toString(),
                    "--output-directory",index.toString(),"--ht-num-threads",Integer.toString(threads)));
            process(command, work, root.resolve("original.log"), timeout);
            checkIndex(index);
            record.put("fasta_sha256", FollowupSupport.hash(fasta));
        } else {
            Path index = Path.of(FollowupSupport.required(opt,"reference")).toAbsolutePath().normalize();
            checkIndex(index);
            Path r1 = input(opt,"read1");
            Path r2 = opt.containsKey("read2") ? input(opt,"read2") : null;
            if (r2 != null && Files.isSameFile(r1,r2)) throw new IllegalArgumentException("The two mates must be distinct FASTQ files");
            long pairs = countReads(r1,r2);
            command.addAll(List.of("-r",index.toString(),"-1",r1.toString()));
            if (r2 != null) command.addAll(List.of("-2",r2.toString()));
            for (String key : List.of("sample","read-group")) if (opt.containsKey(key)) {
                String tag = opt.get(key);
                if (tag.isBlank() || tag.chars().anyMatch(Character::isISOControl))
                    throw new IllegalArgumentException("Use a printable SAM header value for --" + key);
                command.addAll(List.of(key.equals("sample") ? "--RGSM" : "--RGID", tag));
            }
            command.addAll(List.of("--output-directory", work.toString(), "--output-file-prefix", "alignment",
                    "--num-threads", Integer.toString(threads), "--preserve-map-align-order","true"));
            String firstHash=FollowupSupport.hash(r1), secondHash=r2==null?null:FollowupSupport.hash(r2);
            process(command, work, root.resolve("original.log"), timeout);
            long[] tally = summarizeSam(work.resolve("alignment.sam"), pairs, r2 != null);
            if (!firstHash.equals(FollowupSupport.hash(r1)) || (r2!=null && !secondHash.equals(FollowupSupport.hash(r2))))
                throw new IOException("FASTQ changed during alignment. Use stable input files");
            Files.writeString(work.resolve("alignment-summary.tsv"), "read_templates\tprimary_reads\tprimary_mapped\tsecondary_supplementary\n"
                    + pairs + "\t" + tally[0] + "\t" + tally[1] + "\t" + tally[2] + "\n");
            record.put("read1_sha256",firstHash);
            if (r2!=null) record.put("read2_sha256",secondHash);
            record.put("index_configuration_sha256",FollowupSupport.hash(index.resolve("hash_table.cfg.bin")));
        }
        record.put("original_arguments",command);
    }

    private static Path input(Map<String,String> opt, String key) throws IOException {
        Path file = Path.of(FollowupSupport.required(opt,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply --"+key+" with the input file");
        return file;
    }

    private static void checkIndex(Path dir) throws IOException {
        for (String name: List.of("hash_table.cfg.bin","reference.bin")) {
            if (!Files.isRegularFile(dir.resolve(name)) || Files.size(dir.resolve(name)) == 0)
                throw new VariantScoreAnalysis.Unavailable("Supply the completed dragmap-index index directory containing "+name);
        }
        if (!Files.isRegularFile(dir.resolve("hash_table.cmp")) && !Files.isRegularFile(dir.resolve("hash_table.bin")))
            throw new VariantScoreAnalysis.Unavailable("Supply a completed DRAGMAP hash table in --reference");
    }

    private static void process(List<String> argv, Path work, Path log, int limit) throws Exception {
        Process child;
        try {
            child = new ProcessBuilder(argv).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("DRAGMAP could not start. Install Illumina DRAGMAP 1.3.0, check shared libraries and set --executable: "+e.getMessage());
        }
        try {
            if (!child.waitFor(limit,TimeUnit.SECONDS))
                throw new IOException("DRAGMAP timed out. Inspect "+log.getFileName()+" or increase --timeout-seconds");
            if (child.exitValue()!=0) throw new IOException("DRAGMAP exited "+child.exitValue()+". Inspect "+log.getFileName());
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor();
            }
        }
    }

    private static String readName(BufferedReader in, Path file, long row) throws IOException {
        String name = in.readLine();
        if (name == null) return null;
        String sequence=in.readLine(), plus=in.readLine(), quality=in.readLine();
        if (!name.startsWith("@") || name.length()<2 || sequence==null || sequence.isEmpty() || plus==null
                || !plus.startsWith("+") || quality==null || sequence.length()!=quality.length())
            throw new IOException("Invalid four-line FASTQ record "+row+" in "+file.getFileName());
        int end=1;
        while (end<name.length() && !Character.isWhitespace(name.charAt(end))) end++;
        if (end==1) throw new IOException("Empty FASTQ identifier at record "+row);
        String id=name.substring(1,end);
        return id.endsWith("/1") || id.endsWith("/2") ? id.substring(0,id.length()-2) : id;
    }

    static long countReads(Path r1, Path r2) throws IOException {
        long count=0;
        try (var a=FollowupSupport.textReader(r1);var b=r2==null?null:FollowupSupport.textReader(r2)) {
            while (true) {
                String first=readName(a,r1,count+1), second=b==null?null:readName(b,r2,count+1);
                if (b!=null && !java.util.Objects.equals(first,second))
                    throw new IOException("FASTQ mate names or lengths differ at template "+(count+1));
                if (first==null) break;
                count++;
            }
        }
        if (count==0) throw new IOException("Input contains no FASTQ records");
        return count;
    }

    static long[] summarizeSam(Path sam, long expected, boolean paired) throws IOException {
        long primary=0,mapped=0,other=0,first=0,second=0;
        boolean dictionary=false,program=false, records=false;
        try (var reader=Files.newBufferedReader(sam)) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (!records && line.startsWith("@")) {
                    dictionary |= line.startsWith("@SQ\t");
                    program |= line.startsWith("@PG\t") && line.contains("DRAGEN-OS");
                    continue;
                }
                records=true;
                var fields=line.split("\t",12);
                if (fields.length<11) throw new IOException("Incomplete original SAM alignment record");
                int flag=Integer.parseInt(fields[1]);
                if ((flag & 0x900)!=0) { other++; continue; }
                if (paired != ((flag & 1)!=0)) throw new IOException("Primary alignment pairing disagrees with the input");
                primary++;
                if ((flag&4)==0) mapped++;
                if ((flag&64)!=0) first++;
                if ((flag&128)!=0) second++;
            }
        }
        if (!dictionary || !program || primary != expected*(paired?2L:1L) || (paired && (first!=expected || second!=expected)))
            throw new IOException("DRAGMAP SAM headers or primary alignment counts differ from the input FASTQ");
        return new long[]{primary,mapped,other};
    }
}
