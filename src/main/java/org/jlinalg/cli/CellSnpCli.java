/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.nio.charset.StandardCharsets;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Common human SNP counts by barcode, following cellsnp-lite 1.2.2 mode 1a. */
final class CellSnpCli {
    private CellSnpCli() {}
    private static final String HELP = """
            cellsnp count --bam ALIGNED.bam --sites COMMON.vcf[.gz] --barcodes CELLS.tsv --out NEW
              [--min-count 20] [--umi-tag UR|UB]
              Supply a coordinate-sorted human BAM or SAM, a sorted preselected biallelic SNP
              VCF on the same contigs and one CB value per line. No alignment index is needed.
              Keeps the first eligible UMI per site and barcode. The minimum counts all alleles.
              SKIP3. Restore a missing alignment, barcode list or VCF.
              FAIL2. Check coordinate order, CB and UMI tags, SNP alleles and output paths.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("count")) throw new IllegalArgumentException("Choose count");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("bam","sites","barcodes","min-count","umi-tag","out"));
            return VariantScoreAnalysis.execute("cellsnp","count",opts,out,err,
                    (dir,m,w) -> count(opts,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See cellsnp --help.");
            return 2;
        }
    }

    private static void count(Map<String,String> opts, Path dir, Map<String,Object> m,
                              List<String> warnings) throws IOException {
        int min = positive(opts.getOrDefault("min-count","20"),"min-count");
        String tag = opts.getOrDefault("umi-tag","UR");
        if (!Set.of("UR","UB").contains(tag)) throw new IOException("Choose UR or UB for --umi-tag");
        Pin alignment = input(opts,"bam"), variants = input(opts,"sites"), cells = input(opts,"barcodes");
        var columns = new TreeMap<String,Integer>();
        try (var lines = FollowupSupport.textReader(cells.path())) {
            for (String id; (id=lines.readLine())!=null;) {
                if (!id.matches("[!-~]+") || columns.putIfAbsent(id,0)!=null)
                    throw new IOException("Supply unique nonempty ASCII barcode values, one per line");
            }
        }
        if (columns.isEmpty()) throw new IOException("Empty barcode list");
        int column = 0;
        for (var entry : columns.entrySet()) entry.setValue(++column);
        try (var samples = Files.newBufferedWriter(dir.resolve("cellSNP.samples.tsv"))) {
            for (String cb : columns.keySet()) samples.write(cb+"\n");
        }
        long reads = 0, eligible = 0, previous = -1;
        var outputs = new Outputs(min);
        try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                        .open(alignment.path());
             var sites = FollowupSupport.textReader(variants.path());
             var base = new BufferedWriter(new OutputStreamWriter(new BlockCompressedOutputStream(
                     dir.resolve("cellSNP.base.vcf.gz").toFile()),StandardCharsets.UTF_8));
             var ad = Files.newBufferedWriter(dir.resolve("AD.tmp"));
             var dp = Files.newBufferedWriter(dir.resolve("DP.tmp"));
             var oth = Files.newBufferedWriter(dir.resolve("OTH.tmp"))) {
            SAMFileHeader header = reader.getFileHeader();
            if (header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate || header.getSequenceDictionary().isEmpty())
                throw new IOException("Require coordinate-sorted human alignments with a sequence dictionary");
            outputs.open(header,base,ad,dp,oth);
            var cursor = new Candidates(sites,header.getSequenceDictionary());
            // The pending VCF row and sites still reachable by a sorted alignment bound the working set.
            var active = new TreeMap<Long,Site>();
            for (SAMRecord read : reader) {
                reads++;
                if (read.getReadUnmappedFlag()) continue;
                long start = key(read.getReferenceIndex(),read.getAlignmentStart());
                if (start<previous) throw new IOException("Alignments are not coordinate sorted at record "+reads);
                previous = start;
                while (!active.isEmpty() && active.firstKey()<start)
                    outputs.write(active.pollFirstEntry().getValue());
                if ((read.getFlags() & 0x304)!=0 || read.getMappingQuality()<20
                        || read.getReadPairedFlag() && !read.getProperPairFlag()) continue;
                String cb = read.getStringAttribute("CB"), umi = read.getStringAttribute(tag);
                if (cb==null || umi==null || umi.isBlank()) continue;
                Integer cell = columns.get(cb);
                if (cell==null) continue;
                var blocks = read.getAlignmentBlocks();
                int aligned = 0;
                for (AlignmentBlock block : blocks) aligned += block.getLength();
                if (aligned<30) continue;
                eligible++;
                long end = key(read.getReferenceIndex(),read.getAlignmentEnd());
                while (cursor.pending!=null && cursor.pending.key<=end) {
                    if (cursor.pending.key>=start) active.put(cursor.pending.key,cursor.pending);
                    cursor.advance();
                }
                byte[] bases = read.getReadBases();
                if (bases.length==0) throw new IOException("Missing sequence at alignment record "+reads);
                for (AlignmentBlock block : blocks) {
                    long first = key(read.getReferenceIndex(),block.getReferenceStart());
                    for (Site site : active.subMap(first,true,first+block.getLength(),false).values()) {
                        int index = block.getReadStart()-1+(int)(site.key-first);
                        site.observe(cell,umi,(char)bases[index]);
                    }
                }
            }
            while (cursor.pending!=null) cursor.advance();
            for (Site site : active.values()) outputs.write(site);
            if (eligible==0) throw new IOException("No eligible alignments. Check CB, "+tag+", barcode list, flags, MAPQ and aligned length");
            if (outputs.rows==0) warnings.add("No sites passed. Check genome build, overlap and --min-count before downstream use.");
            m.put("candidate_sites",cursor.count);
        }
        outputs.finish(dir,columns.size());
        m.put("bam_sha256",alignment.sha256());
        m.put("sites_sha256",variants.sha256());
        m.put("barcodes_sha256",cells.sha256());
        m.put("umi_tag",tag);
        m.put("minimum_count",min);
        m.put("input_reads",reads);
        m.put("eligible_reads",eligible);
        m.put("retained_sites",outputs.rows);
        m.put("barcodes",columns.size());
        alignment.check();
        variants.check();
        cells.check();
    }

    private static long key(int sequence,int pos) {
        return ((long)sequence<<32)+pos;
    }

    private static final class Candidates {
        final BufferedReader in;
        final SAMSequenceDictionary dictionary;
        Site pending;
        long count, previous = -1;

        Candidates(BufferedReader in, SAMSequenceDictionary dictionary) throws IOException {
            this.in = in;
            this.dictionary = dictionary;
            String line;
            do { line = in.readLine(); } while (line!=null && line.startsWith("##"));
            if (line==null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"))
                throw new IOException("Supply a VCF with a #CHROM header");
            advance();
            if (pending==null) throw new IOException("No candidate SNPs in VCF");
        }

        void advance() throws IOException {
            String line = in.readLine();
            if (line==null) { pending=null; return; }
            count++;
            String[] f = line.split("\t",9);
            if (f.length<8 || f[3].length()!=1 || f[4].length()!=1
                    || !"ACGT".contains(f[3]) || !"ACGT".contains(f[4]) || f[3].equals(f[4]))
                throw new IOException("Require biallelic A/C/G/T SNPs at VCF record "+count);
            var sequence = dictionary.getSequence(f[0]);
            int pos = positive(f[1],"POS");
            if (sequence==null || pos>sequence.getSequenceLength())
                throw new IOException("VCF contig or position absent from the alignment dictionary at "+f[0]+":"+pos);
            long k = key(sequence.getSequenceIndex(),pos);
            if (k<=previous) throw new IOException("Require unique positions in alignment dictionary order at VCF record "+count);
            previous = k;
            pending = new Site(k,f[0],pos,f[3].charAt(0),f[4].charAt(0));
        }
    }

    private static final class Cell {
        final Set<String> seen = new HashSet<>();
        int ad, dp, oth;
    }

    private record Site(long key,String chrom,int pos,char ref,char alt,TreeMap<Integer,Cell> cells) {
        Site(long key,String chrom,int pos,char ref,char alt) {
            this(key,chrom,pos,ref,alt,new TreeMap<>());
        }

        void observe(int column,String umi,char base) {
            var cell = cells.computeIfAbsent(column,unused -> new Cell());
            if (!cell.seen.add(umi)) return;
            if (base==alt) cell.ad++;
            if (base==ref || base==alt) cell.dp++;
            else cell.oth++;
        }
    }

    private static final class Outputs {
        private static final String[] TAGS = {"AD","DP","OTH"};
        final long[] nonzero = new long[3];
        final int minimum;
        long rows;
        BufferedWriter base;
        BufferedWriter[] bodies;

        Outputs(int minimum) { this.minimum=minimum; }

        void open(SAMFileHeader header, BufferedWriter vcf, BufferedWriter... matrices) throws IOException {
            base = vcf;
            bodies = matrices;
            base.write("##fileformat=VCFv4.2\n##source=OmicsMatic-cellsnp\n");
            for (var seq : header.getSequenceDictionary().getSequences())
                base.write("##contig=<ID="+seq.getSequenceName()+",length="+seq.getSequenceLength()+">\n");
            base.write("""
                    ##INFO=<ID=AD,Number=1,Type=Integer,Description="Alternate UMI count">
                    ##INFO=<ID=DP,Number=1,Type=Integer,Description="Reference plus alternate UMI count">
                    ##INFO=<ID=OTH,Number=1,Type=Integer,Description="Other UMI count">
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
                    """);
        }

        void write(Site site) throws IOException {
            long ad=0, dp=0, oth=0;
            for (Cell cell : site.cells.values()) {
                ad+=cell.ad;
                dp+=cell.dp;
                oth+=cell.oth;
            }
            if (dp+oth<minimum) return;
            rows++;
            base.write(site.chrom+"\t"+site.pos+"\t.\t"+site.ref+"\t"+site.alt
                    +"\t.\tPASS\tAD="+ad+";DP="+dp+";OTH="+oth+"\n");
            for (var entry : site.cells.entrySet()) {
                int column = entry.getKey();
                Cell cell = entry.getValue();
                emit(0,column,cell.ad);
                emit(1,column,cell.dp);
                emit(2,column,cell.oth);
            }
        }

        void emit(int tag,int column,int value) throws IOException {
            if (value==0) return;
            bodies[tag].write(rows+" "+column+" "+value+"\n");
            nonzero[tag]++;
        }

        void finish(Path dir,int columns) throws IOException {
            for (int i=0;i<TAGS.length;i++) {
                Path body = dir.resolve(TAGS[i]+".tmp");
                Path target = dir.resolve("cellSNP.tag."+TAGS[i]+".mtx");
                Files.writeString(target,"%%MatrixMarket matrix coordinate integer general\n%\n"
                        +rows+" "+columns+" "+nonzero[i]+"\n");
                try (var out = Files.newOutputStream(target,StandardOpenOption.APPEND)) { Files.copy(body,out); }
                Files.delete(body);
            }
        }
    }
}
