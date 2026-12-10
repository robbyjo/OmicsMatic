/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

final class Biobambam2Capture {
    private Biobambam2Capture() {}

    static final String HELP = """
        biobambam2 capture-pairs --bam UNMAPPED_PAIRS.bam --reference BWA_INDEX_PREFIX --out NEW
          [--input-stage raw|tagged] [--bin-dir DIR] [--bwa PATH] [--samtools PATH]
          [--threads N] [--timeout-seconds N]
          Input must have adjacent primary read1/read2 mates in original sequence orientation.
          Raw runs original adapter detection. Tagged consumes pre-existing as/a3 annotations.
          The workflow clips, aligns, restores the clipped bases and source tags, and marks duplicates.
          Outputs reads.bam, reads.bam.csi, both marking metrics, and records.tsv.
          Use biobambam2 2.0.79, BWA 0.7.17-r1188 and samtools. See WARNINGS.md for recovery.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args,Set.of("bam","reference","input-stage","bin-dir","bwa",
                    "samtools","threads","timeout-seconds","out"));
            return VariantScoreAnalysis.execute("biobambam2","capture-pairs",options,out,err,
                    (dir,manifest,warnings) -> execute(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See biobambam2 capture-pairs --help.");
            return 2;
        }
    }

    static Map<String,String> indexHashes(Path prefix) throws IOException {
        var hashes = new TreeMap<String,String>();
        String variant=Files.isReadable(Path.of(prefix+".64.bwt")) ? ".64" : "";
        for (String ext : List.of(".amb",".ann",".bwt",".pac",".sa",".alt")) {
            String suffix=variant+ext;
            Path component=Path.of(prefix+suffix);
            if (ext.equals(".alt") && Files.notExists(component)) continue;
            if (!Files.isRegularFile(component)) throw new VariantScoreAnalysis.Unavailable(
                    "Missing BWA index " + component + ". Restore the complete matching BWA index or run bwa index on your reference FASTA");
            if (!ext.equals(".alt") && Files.size(component)==0) throw new IOException("Empty BWA index component " + component);
            hashes.put(suffix,FollowupSupport.hash(component));
        }
        return hashes;
    }

    private record Counts(long records, long primary, long mappedPrimary, long duplicatePrimary, long adapterTags,
                          long storedClips, long softClippedPrimary) {
        String line(String stage) {
            return stage+"\t"+records+"\t"+primary+"\t"+mappedPrimary+"\t"+duplicatePrimary+"\t"+adapterTags+"\t"+storedClips+"\t"+softClippedPrimary+"\n";
        }
    }

    private static Counts count(Path file, String stage) throws IOException {
        var end=BlockCompressedInputStream.checkTermination(file);
        if (end == BlockCompressedInputStream.FileTermination.DEFECTIVE)
            throw new IOException("Truncated or invalid BAM " + file.getFileName());
        long rows=0, primary=0, mapped=0, duplicates=0, tags=0, saved=0, soft=0;
        String pending=null;
        boolean input=stage.equals("raw") || stage.equals("tagged");
        try (SamReader reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(file)) {
            if (reader.type()!=SamReader.Type.BAM_TYPE && reader.type()!=SamReader.Type.BAM_CSI_TYPE)
                throw new IOException("Expected BAM for " + stage + " at " + file.getFileName());
            for (SAMRecord record:reader) {
                rows++;
                if (stage.equals("tagged")) {
                    if (!(record instanceof BAMRecord bam)) throw new IOException("Expected binary BAM record at row "+rows);
                    Biobambam2ClipTags.read(bam);
                }
                boolean tagged=record.hasAttribute("as") || record.hasAttribute("a3");
                if (tagged) tags++;
                if (record.hasAttribute("qs")) saved++;
                if (input) {
                    if (record.isSecondaryOrSupplementary() || !record.getReadPairedFlag() ||
                            !record.getReadUnmappedFlag() || !record.getMateUnmappedFlag() || record.getReadNegativeStrandFlag())
                        throw new IOException("Input row "+rows+" must be a primary unmapped pair in original sequence orientation");
                    boolean first=pending==null;
                    if (record.getFirstOfPairFlag()!=first || record.getSecondOfPairFlag()==first ||
                            (!first && !record.getReadName().equals(pending)))
                        throw new IOException("Input mates are not adjacent in read1/read2 order at row "+rows);
                    pending=first ? record.getReadName() : null;
                    if (record.hasAttribute("qs") || record.hasAttribute("qq"))
                        throw new IOException("Input at row "+rows+" already stores clipped bases. Supply full-length reads for clipping");
                    if (stage.equals("raw") && tagged)
                        throw new IOException("Input already contains adapter tags. Select --input-stage tagged to use them");
                    if (record.getReadLength()==0 || record.getBaseQualities().length!=record.getReadLength())
                        throw new IOException("Missing sequence or base qualities at row "+rows+". Restore the original paired library");
                }
                if (!record.isSecondaryOrSupplementary()) {
                    primary++;
                    if (!record.getReadUnmappedFlag()) {
                        mapped++;
                        if (record.getCigar().containsOperator(CigarOperator.S)) soft++;
                    }
                    if (record.getDuplicateReadFlag()) duplicates++;
                }
            }
        }
        if (input && (pending!=null || rows==0)) throw new IOException("Supply at least one complete read pair");
        return new Counts(rows,primary,mapped,duplicates,tags,saved,soft);
    }

    private static final class Runner {
        final Path scratch;
        final String bins, bwa, samtools;
        final int timeout;
        final List<List<String>> commands=new ArrayList<>();

        Runner(Path out, Map<String,String> options) throws IOException {
            scratch=Files.createDirectory(out.resolve("scratch"));
            bins=options.getOrDefault("bin-dir",System.getenv().getOrDefault("BIOBAMBAM2_BIN_DIR",""));
            bwa=FollowupSupport.executable(options.getOrDefault("bwa","bwa"));
            samtools=FollowupSupport.executable(options.getOrDefault("samtools","samtools"));
            timeout=FollowupSupport.integer(options,"timeout-seconds",86400,1,604800);
        }

        String binary(String name) {
            if (name.equals("bwa")) return bwa;
            if (name.equals("samtools")) return samtools;
            return bins.isEmpty() ? name : Path.of(bins).toAbsolutePath().normalize().resolve(name).toString();
        }

        void checkTools(boolean raw, Map<String,Object> manifest) throws Exception {
            var names=new ArrayList<>(List.of("bamreset","bamadapterclip","bamtofastq","bam12split","bam12auxmerge","bamsormadup","bamstreamingmarkduplicates"));
            if (raw) names.add("bamadapterfind");
            for (String name:names)
                Biobambam2Original.process(List.of(binary(name),"--version"),null,null,scratch.resolve(name+".version"),scratch,30,"2.0.79");
            Path bv=scratch.resolve("bwa.version");
            String setup="Install BWA 0.7.17-r1188 with tools/literature/bwa_pairing/install_linux.py or supply --bwa PATH";
            int code=Biobambam2Original.invoke(List.of(bwa),null,null,bv,scratch,30,setup);
            if (code!=1 || Files.readAllLines(bv).stream().noneMatch(s->s.trim().equals("Version: 0.7.17-r1188")))
                throw new VariantScoreAnalysis.Unavailable("Expected BWA 0.7.17-r1188. "+setup);
            Path sv=scratch.resolve("samtools.version");
            String help="Install samtools with view and CSI index support, or supply --samtools PATH";
            int sc=Biobambam2Original.invoke(List.of(samtools,"--version"),null,null,sv,scratch,30,help);
            String samVersion;
            try (var reader=Files.newBufferedReader(sv,java.nio.charset.StandardCharsets.ISO_8859_1)) {
                samVersion=reader.readLine();
            }
            if (sc!=0 || samVersion==null || !samVersion.startsWith("samtools ")) throw new VariantScoreAnalysis.Unavailable(help);
            manifest.put("samtools_version",samVersion);
            manifest.put("bwa_version","0.7.17-r1188");
            manifest.put("biobambam2_version","2.0.79");
        }

        void run(String name, Path in, Path out, String... options) throws Exception {
            var cmd=new ArrayList<String>();
            cmd.add(binary(name));
            cmd.addAll(List.of(options));
            commands.add(List.copyOf(cmd));
            Path log=scratch.resolve(commands.size()+"-"+name+".log");
            Biobambam2Original.process(cmd,in,out,log,scratch,timeout,null);
            if (name.equals("bwa")) {
                try (var lines=Files.lines(log,java.nio.charset.StandardCharsets.ISO_8859_1)) {
                    if (lines.anyMatch(line->line.contains("load the bwa index from shared memory")))
                        throw new IOException("BWA loaded a shared-memory index. Restore the verified on-disk index under a unique prefix and retry");
                }
            }
        }
    }

    private static void execute(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Path input=Path.of(FollowupSupport.required(options,"bam")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Restore the paired input BAM at "+input);
        Path prefix=Path.of(FollowupSupport.required(options,"reference")).toAbsolutePath().normalize();
        String stage=options.getOrDefault("input-stage","raw");
        if (!Set.of("raw","tagged").contains(stage)) throw new IllegalArgumentException("--input-stage must be raw or tagged");
        int threads=FollowupSupport.integer(options,"threads",1,1,256);
        String hash=FollowupSupport.hash(input);
        Counts start=count(input,stage);
        if (stage.equals("tagged") && start.adapterTags()==0)
            warnings.add("The tagged input contains no as/a3 detections. Confirm adapter detection ran before interpreting the clipping counts.");
        var reference=indexHashes(prefix);
        Runner r=new Runner(dir,options);
        r.checkTools(stage.equals("raw"),manifest);
        Path tagged=input;
        if (stage.equals("raw")) {
            tagged=r.scratch.resolve("tagged.bam");
            r.run("bamadapterfind",input,tagged,"level=0","threads="+threads,"verbose=0");
        }
        Path reset=r.scratch.resolve("reset.bam");
        r.run("bamreset",tagged,reset,"resetaux=0","level=0","verbose=0");
        if (!tagged.equals(input)) Files.delete(tagged);
        Path clipped=r.scratch.resolve("clipped.bam");
        r.run("bamadapterclip",reset,clipped,"level=0","verbose=0");
        Files.delete(reset);
        Counts afterClip=count(clipped,"clipped");
        Path fastq=r.scratch.resolve("interleaved.fastq");
        r.run("bamtofastq",clipped,fastq,"collate=2","T="+r.scratch.resolve("collation"));
        Path sam=r.scratch.resolve("aligned.sam");
        r.run("bwa",null,sam,"mem","-t",Integer.toString(threads),"-p","-Y","-K","100000000",prefix.toString(),fastq.toString());
        Files.delete(fastq);
        Path aligned=r.scratch.resolve("rank-pairs.bam");
        r.run("samtools",null,aligned,"view","--no-PG","-b",sam.toString());
        Files.delete(sam);
        Path split=r.scratch.resolve("rank-single.bam");
        r.run("bam12split",aligned,split,"level=0","verbose=0");
        Files.delete(aligned);
        Path restored=r.scratch.resolve("restored.bam");
        r.run("bam12auxmerge",split,restored,"level=0","rankstrip=1","ranksplit=0","zztoname=0",
                "clipreinsert=1","sanity=1",clipped.toString());
        Files.delete(split);
        Files.delete(clipped);
        Path sorted=r.scratch.resolve("sorted.bam");
        r.run("bamsormadup",restored,sorted,"threads="+threads,"SO=coordinate","level=0","verbose=0","fixmate=1",
                "adddupmarksupport=1","tmpfile="+r.scratch.resolve("sort"),"M="+dir.resolve("sort-metrics.txt"));
        Files.delete(restored);
        Path reads=dir.resolve("reads.bam");
        r.run("bamstreamingmarkduplicates",sorted,reads,"level=0","verbose=0","tmpfile="+r.scratch.resolve("mark"),
                "M="+dir.resolve("metrics.txt"));
        Files.delete(sorted);
        r.run("samtools",null,null,"index","-c",reads.toString(),dir.resolve("reads.bam.csi").toString());
        Counts result=count(reads,"final");
        if (start.primary()!=afterClip.primary() || start.primary()!=result.primary())
            throw new IOException("Primary read count changed through clipping or alignment. Check pairing and input quality");
        for (String product:List.of("metrics.txt","sort-metrics.txt","reads.bam.csi"))
            if (!Files.isRegularFile(dir.resolve(product)) || Files.size(dir.resolve(product))==0)
                throw new IOException("Expected output missing or empty: "+product);
        if (!hash.equals(FollowupSupport.hash(input)) || !reference.equals(indexHashes(prefix)))
            throw new IOException("Input or reference changed while running. Restore a stable copy before retrying");
        manifest.put("commands",r.commands);
        manifest.put("source_bam_sha256",hash);
        manifest.put("bwa_index_sha256",reference);
        Files.writeString(dir.resolve("records.tsv"),"stage\trecords\tprimary\tmapped_primary\tduplicate_primary\tadapter_tagged\tqs_tagged\tsoft_clipped_primary\n"
                +start.line("input")+afterClip.line("after_clipping")+result.line("marked"));
        FollowupSupport.removeTree(r.scratch);
    }
}
