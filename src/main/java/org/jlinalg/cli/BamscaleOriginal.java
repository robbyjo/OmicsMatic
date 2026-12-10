/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Original NCBI BAMscale strand-specific coverage. */
final class BamscaleOriginal {
    private BamscaleOriginal() {}
    static final String SETUP="Build NCBI BAMscale v0.0.9 with tools/literature/bamscale/runtime_install.py or supply --bamscale /path/to/BAMscale (BAMSCALE_EXECUTABLE).";
    static final String HELP="""
        bamscale endseq-original --bam FILE --out NEW [--bamscale EXECUTABLE]
          [--normalization rpm|genome|none] [--rpm-denominator N] [--binsize BP]
          [--mapq 0..255] [--threads N] [--libtype auto|single|paired]
          [--keep-duplicates true|false] [--negative-reverse true|false] [--timeout-seconds N]
        Supply a coordinate-sorted BAM and its adjacent BAI. RPM (default) uses indexed
        mapped alignments across the input unless you supply a whole-library denominator.
        For a regional BAM, supply the full library's denominator to retain its RPM units.
        Genome uses the release's per-strand genome scaling. None uses a factor of one.
        The original outputs are positive.bw, negative.bw and log2.bw; upstream.log,
        manifest.yaml and analysis-status.json retain provenance. The source's single-end
        positive track is the SAM reverse strand. The release crashes in endseqr; use
        unsigned output and invert the negative track in the viewer. No blacklist subtraction is implicit.
        Exit 3 skips missing input or software. Exit 2 reports invalid data or failed runs.
        Read WARNINGS.md for the action. See docs/literature/bamscale/ORIGINAL.md.
        """+SETUP+"\n";
    private static final Set<String> OPTIONS=Set.of("bam","out","bamscale","binsize","mapq","threads","libtype",
            "normalization","rpm-denominator","keep-duplicates","negative-reverse","timeout-seconds");
    private static final Pattern VERSION=Pattern.compile("(?m)^Version:\\s+v0\\.0\\.9\\s*$");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if(args.length==0 || List.of(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("BAMscale","endseq-original",opts,out,err,
                    (work,m,w)->analyze(opts,work,m,w));
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See bamscale endseq-original --help.");return 2;}
    }

    record Library(Path bam,Path index,long mapped) {}
    static Library readLibrary(Path input) throws IOException {
        Path bam=input.toAbsolutePath().normalize();
        if(!Files.isRegularFile(bam)) throw new VariantScoreAnalysis.Unavailable("Supply a readable coordinate-sorted --bam file");
        Path index=Path.of(bam+".bai");
        if(!Files.isRegularFile(index) && bam.getFileName().toString().endsWith(".bam")) {
            String name=bam.getFileName().toString();
            index=bam.resolveSibling(name.substring(0,name.length()-4)+".bai");
        }
        if(!Files.isRegularFile(index)) throw new VariantScoreAnalysis.Unavailable("Create an adjacent BAI with samtools index "+bam);
        try(SamReader r=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                .open(SamInputResource.of(bam).index(index))) {
            if(r.type()!=SamReader.Type.BAM_TYPE || r.getFileHeader().getSortOrder()!=SAMFileHeader.SortOrder.coordinate ||
                    r.getFileHeader().getSequenceDictionary().isEmpty()) throw new IOException("Expected a coordinate-sorted BAM with a sequence dictionary; sort and index the input");
            long mapped=0;
            var idx=r.indexing().getIndex();
            int references=r.getFileHeader().getSequenceDictionary().size();
            for(int i=0;i<references;i++) {
                BAMIndexMetaData meta=idx.getMetaData(i);
                if(meta==null) throw new IOException("BAI lacks mapped-count metadata; recreate it with samtools index");
                mapped+=Integer.toUnsignedLong(meta.getAlignedRecordCount());
            }
            return new Library(bam,index,mapped);
        }
    }

    private static void analyze(Map<String,String> o,Path work,Map<String,Object> m,List<String> warnings) throws Exception {
        String norm=o.getOrDefault("normalization","rpm"), libtype=o.getOrDefault("libtype","auto");
        if(!Set.of("rpm","genome","none").contains(norm)) throw new IOException("Choose rpm, genome or none for --normalization");
        if(!Set.of("auto","single","paired").contains(libtype)) throw new IOException("Choose auto, single or paired for --libtype");
        if(o.containsKey("rpm-denominator") && !norm.equals("rpm")) throw new IOException("--rpm-denominator requires --normalization rpm");
        int binsize=FollowupSupport.integer(o,"binsize",20,1,Integer.MAX_VALUE);
        int threads=FollowupSupport.integer(o,"threads",1,1,1024);
        int mapq=FollowupSupport.integer(o,"mapq",0,0,255);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        boolean keep=FollowupSupport.bool(o,"keep-duplicates",false);
        if(FollowupSupport.bool(o,"negative-reverse",false))
            throw new IOException("BAMscale v0.0.9 endseqr crashed on valid data. Use the unsigned endseq tracks and invert negative.bw in the viewer");
        String op="endseq";
        Library input=readLibrary(Path.of(FollowupSupport.required(o,"bam")));
        long denominator=o.containsKey("rpm-denominator")?Long.parseLong(o.get("rpm-denominator")):input.mapped;
        if(norm.equals("rpm") && denominator<1) throw new IOException("RPM requires a positive whole-library count; check the BAM, BAI and --rpm-denominator");
        String exe=FollowupSupport.executable(o.getOrDefault("bamscale",System.getenv().getOrDefault("BAMSCALE_EXECUTABLE","BAMscale")));
        Path banner=work.getParent().resolve("version.log"), log=work.getParent().resolve("upstream.log");
        int bannerCode;
        try {bannerCode=invoke(List.of(exe),work,banner,30);}
        catch(IOException e) {throw new VariantScoreAnalysis.Unavailable(e.getMessage()+". "+SETUP);}
        if(bannerCode!=0 || !VERSION.matcher(Files.readString(banner)).find())
            throw new VariantScoreAnalysis.Unavailable("Expected the top-level BAMscale v0.0.9 banner. Inspect version.log. "+SETUP);
        List<String> command=new ArrayList<>(List.of(exe,"scale","--bam",input.bam.toString(),"--operation",op,
                "--binsize",Integer.toString(binsize),"--mapq",Integer.toString(mapq),"--threads",Integer.toString(threads)));
        if(!libtype.equals("auto")) command.addAll(List.of("--libtype",libtype));
        if(keep) command.add("--keepdup");
        if(!norm.equals("genome")) command.addAll(List.of("--scale","custom","--factor",norm.equals("rpm")?Double.toString(1e6/denominator):"1"));
        m.put("command",command);m.put("upstream_release","v0.0.9");m.put("upstream_source","faf0bf4af6804f2332c7c1fc58a291faa383bfc8");
        m.put("bam_sha256",FollowupSupport.hash(input.bam));m.put("bai_sha256",FollowupSupport.hash(input.index));
        m.put("index_mapped_alignments",input.mapped);m.put("normalization",norm);
        if(norm.equals("rpm")) {
            m.put("rpm_denominator",denominator);m.put("rpm_denominator_source",o.containsKey("rpm-denominator")?"supplied":"indexed mapped alignments");
            m.put("factor_both_strands",1e6/denominator);
        }
        int exit=invoke(command,work,log,timeout);
        if(exit!=0) throw new IOException("BAMscale exited "+exit+". Inspect upstream.log and check the BAM/index pair and available memory");
        var report=Files.readAllLines(log);
        if(report.stream().anyMatch(l->l.strip().startsWith("ERROR:")||l.startsWith("[E::")))
            throw new IOException("Release reported an error despite its exit status. Inspect upstream.log and verify the BAM and index");
        var scales=report.stream().map(String::strip).filter(l->l.startsWith("Genome scale:")).toList();
        if(scales.size()!=2 || scales.stream().anyMatch(l->!Double.isFinite(Double.parseDouble(l.split(":")[1].trim()))))
            throw new IOException("Incomplete or nonfinite strand scaling. Inspect upstream.log for empty strands or use an explicit RPM denominator or unit scaling");
        m.put("source_strand_scale",scales);
        if(report.stream().anyMatch(l->l.strip().equals("Bases sequenced: 0.000000")))
            warnings.add("The source reports zero aligned bases on at least one strand. Inspect its coverage and upstream.log.");
        for(String track:List.of("positive","negative","log2")) {
            Path source=work.resolve(input.bam.getFileName()+"."+track+"."+op+".bw");
            long covered=validateBigWig(source);
            m.put(track+"_stored_bases",covered);
            if(covered==0) warnings.add("The original "+track+".bw contains no stored intervals. Check strand support, input coverage and bin size before interpreting this track.");
            Files.move(source,work.resolve(track+".bw"));
        }
    }

    static long validateBigWig(Path file) throws IOException {
        if(!Files.isRegularFile(file)||Files.size(file)<64) throw new IOException("Missing or truncated "+file.getFileName()+". Inspect upstream.log");
        try(RandomAccessFile r=new RandomAccessFile(file.toFile(),"r")) {
            if(Integer.reverseBytes(r.readInt())!=0x888ffc26) throw new IOException("Invalid BigWig header in "+file.getFileName());
            r.seek(r.length()-4);
            if(Integer.reverseBytes(r.readInt())!=0x888ffc26) throw new IOException("Incomplete BigWig trailer in "+file.getFileName());
            r.seek(44);
            long summary=Long.reverseBytes(r.readLong());
            if(summary<64 || summary>r.length()-44) throw new IOException("Incomplete BigWig summary in "+file.getFileName());
            r.seek(summary);
            long covered=Long.reverseBytes(r.readLong());
            if(covered<0) throw new IOException("Invalid stored base count in "+file.getFileName());
            return covered;
        }
    }

    private static int invoke(List<String> args,Path work,Path log,int seconds) throws IOException,InterruptedException {
        Process p=new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            if(p.waitFor(seconds,TimeUnit.SECONDS)) return p.exitValue();
            throw new IOException("BAMscale timed out; inspect the log and adjust --timeout-seconds if needed");
        } finally {if(p.isAlive()) {p.destroyForcibly();p.waitFor();}}
    }
}
