/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import java.io.*;
import java.lang.reflect.Array;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

/** Intersects ordered X-chromosome read counts with the hapCon phased reference. */
final class HapconPrepare {
    private HapconPrepare() {}
    static final String HELP = """
            hapcon prepare --input READS --format mpileup|legacy-mpileup|bamtable --reference X.hdf5 --meta META.tsv --out NEW
              [--contaminant CEU] [--exclude AFR] [--n-ref 2504]
            Supply one X-chromosome pileup or a headerless CHROM POS A C G T count table,
            from reads already filtered for base and mapping quality. Use a matching assembly.
            Population lists accept comma-separated pop or super_pop values. ALL includes all contaminants.
            NONE keeps all copying populations. Writes sites.tsv.gz and calibration.tsv for hapcon estimate.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(args, Set.of("input","format","reference","meta","out","contaminant","exclude","n-ref"));
            return VariantScoreAnalysis.execute("hapcon","prepare",options,out,err,
                    (dir, manifest, warnings) -> prepare(options,dir,manifest,warnings));
        } catch (RuntimeException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See hapcon prepare --help.");
            return 2;
        }
    }

    record Site(int index, int position, double map, char ref, char alt, int refReads, int altReads) {}
    record Population(BitSet copying, BitSet contaminating) {}
    static final class Reads {
        final List<Site> sites = new ArrayList<>();
        long flankingMajor, flankingMinor, skippedDepth, rows;
    }

    private static String text(Object values, int i) {
        Object value = Array.get(values,i);
        return value instanceof byte[] bytes ? new String(bytes,StandardCharsets.UTF_8) : value.toString();
    }

    private static Set<String> names(String value, String empty) throws IOException {
        if (value.equals(empty)) return Set.of();
        Set<String> result = new LinkedHashSet<>();
        for (String field : value.split(",",-1)) {
            if (field.isBlank() || !result.add(field.trim())) throw new IOException("Invalid population list " + value);
        }
        return result;
    }

    static Population populations(Object samples, Path meta, String exclude, String contam, int limit) throws IOException {
        var excluded = names(exclude,"NONE");
        var contaminants = contam.equals("OOA") ? Set.of("EUR","EAS","SAS","AMR") : names(contam,"ALL");
        var copying = new BitSet();
        var contaminating = new BitSet();
        Set<String> known = new HashSet<>();
        try (var r = FollowupSupport.textReader(meta)) {
            String first = r.readLine();
            if (first == null) throw new IOException("Empty reference metadata");
            var header = Arrays.asList(first.split("\t",-1));
            int id = header.indexOf("sample"), pop = header.indexOf("pop"), group = header.indexOf("super_pop");
            if (id < 0 || pop < 0 || group < 0) throw new IOException("Metadata requires sample, pop and super_pop columns");
            int index = 0, selected = 0;
            for (String line; (line = r.readLine()) != null; index++) {
                String[] f = line.split("\t",-1);
                if (f.length != header.size() || index >= Array.getLength(samples) || !f[id].equals(text(samples,index)))
                    throw new IOException("Metadata sample order differs from the reference at row " + (index+2));
                known.add(f[pop]); known.add(f[group]);
                if (selected < limit && !excluded.contains(f[pop]) && !excluded.contains(f[group])) {
                    copying.set(2*index,2*index+2); selected++;
                }
                if (contaminants.isEmpty() || contaminants.contains(f[pop]) || contaminants.contains(f[group]))
                    contaminating.set(2*index,2*index+2);
            }
            if (index != Array.getLength(samples)) throw new IOException("Missing reference metadata rows");
        }
        if (!known.containsAll(excluded) || !known.containsAll(contaminants))
            throw new IOException("Unknown population label. Check the metadata or use NONE for an empty exclusion list");
        if (copying.isEmpty() || contaminating.isEmpty()) throw new IOException("Empty copying or contaminant population");
        return new Population(copying,contaminating);
    }

    private static void prepare(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path input = Path.of(FollowupSupport.required(o,"input")), reference = Path.of(FollowupSupport.required(o,"reference"));
        Path meta = Path.of(FollowupSupport.required(o,"meta"));
        String format = o.getOrDefault("format","mpileup");
        if (!Set.of("mpileup","legacy-mpileup","bamtable").contains(format)) throw new IOException("Unknown read-count format");
        for (Path p : List.of(input,reference,meta)) if (!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
        try (var h = new HdfFile(reference.toFile())) {
            Dataset gt = h.getDatasetByPath("/calldata/GT");
            int[] shape = gt.getDimensions();
            Object samples = h.getDatasetByPath("/samples").getDataFlat();
            if (shape.length != 3 || shape[2] != 2 || shape[1] != Array.getLength(samples) || shape[1] == 0)
                throw new IOException("Expected a loci by samples by two GT reference dataset");
            Population pop = populations(samples,meta,o.getOrDefault("exclude","AFR"),o.getOrDefault("contaminant","CEU"),
                    FollowupSupport.integer(o,"n-ref",2504,1,Integer.MAX_VALUE));
            Reads reads = readSites(h,shape[0],input,format);
            if (reads.sites.isEmpty()) throw new IOException("No covered biallelic X sites matched. Check assembly, contig and panel");
            writeSites(gt,shape,reads.sites,pop,dir,manifest);
            long flankDepth = Math.addExact(reads.flankingMajor,reads.flankingMinor);
            double raw = flankDepth == 0 ? Double.NaN : (double) reads.flankingMinor / flankDepth;
            double used = raw > 0 ? raw : 0.001;
            try (var w = VariantScoreAnalysis.output(dir,"calibration.tsv","flanking_major","flanking_minor","observed_discordance","applied_discordance","biallelic_error")) {
                w.printRecord(reads.flankingMajor,reads.flankingMinor,flankDepth == 0 ? "NA" : raw,used,used/3);
            }
            if (!(raw > 0)) warnings.add("Zero flanking discordance or insufficient multi-read flanks. The hapCon fallback uses 0.001 total discordance.");
            if (reads.skippedDepth > 0) warnings.add("Excluded " + reads.skippedDepth + " pileup rows above depth 127, following hapCon v0.70.");
            manifest.put("input_rows",reads.rows); manifest.put("covered_markers",reads.sites.size());
            manifest.put("input_format",format); manifest.put("effective_biallelic_error",used/3);
            manifest.put("reference_sha256",FollowupSupport.hash(reference)); manifest.put("metadata_sha256",FollowupSupport.hash(meta));
        }
    }

    private static Reads readSites(HdfFile h,int loci,Path input,String format) throws IOException {
        Object pos = h.getDatasetByPath("/variants/POS").getDataFlat(), map = h.getDatasetByPath("/variants/MAP").getDataFlat();
        Object ref = h.getDatasetByPath("/variants/REF").getDataFlat();
        Dataset altData = h.getDatasetByPath("/variants/ALT");
        Object alt = altData.getDataFlat(); int[] altShape = altData.getDimensions();
        if (Array.getLength(pos)!=loci || Array.getLength(map)!=loci || Array.getLength(ref)!=loci || altShape.length<1 ||
                altShape.length>2 || altShape[0]!=loci || (altShape.length==2 && altShape[1]<1))
            throw new IOException("Reference variant dimensions differ");
        int stride = altShape.length==2 ? altShape[1] : 1;
        int[] positions = new int[loci];
        for (int i=0; i<loci; i++) {
            positions[i] = Math.toIntExact(((Number)Array.get(pos,i)).longValue());
            if (positions[i]<1 || (i>0 && positions[i]<=positions[i-1])) throw new IOException("Expected increasing unique X reference positions");
        }
        var reads = new Reads();
        try (BufferedReader r = FollowupSupport.textReader(input)) {
            int previous=0;
            for (String line; (line=r.readLine())!=null;) {
                reads.rows++;
                String[] f=line.indexOf('\t')>=0 ? line.split("\t",-1) : line.trim().split("\\s+");
                try {
                    if (f.length!=6) throw new IOException("Expected six single-sample columns");
                    if (!(f[0].equals("X") || f[0].equals("chrX") || f[0].equals("23") || f[0].equals("chr23")))
                        throw new IOException("Select the X chromosome before preparing the input");
                    int bp=Integer.parseInt(f[1]);
                    if (bp<=previous) throw new IOException("Expected positive, strictly increasing positions");
                    previous=bp;
                    int[] counts;
                    int coverage;
                    if (format.equals("bamtable")) {
                        counts=new int[4]; coverage=0;
                        for (int j=0; j<4; j++) {
                            counts[j]=Integer.parseInt(f[j+2]); if (counts[j]<0) throw new IOException("Negative read count");
                            coverage=Math.addExact(coverage,counts[j]);
                        }
                    } else {
                        coverage=Integer.parseInt(f[3]);
                        if (coverage<0 || f[2].length()!=1) throw new IOException("Invalid pileup depth or reference base");
                        if (coverage>127) { reads.skippedDepth++; continue; }
                        if (coverage>0 && f[5].length()!=coverage) throw new IOException("Pileup quality length differs from read depth");
                        counts=HapconPileup.counts(f[4],f[2].charAt(0),coverage,format.equals("legacy-mpileup"));
                    }
                    if (coverage==0) continue;
                    int i=Arrays.binarySearch(positions,bp);
                    String rr=i<0?"":text(ref,i), aa=i<0?"":text(alt,i*stride);
                    boolean focal=bp>=5_000_000 && bp<=154_900_000 && rr.length()==1 && aa.length()==1 &&
                            HapconPileup.base(rr.charAt(0))>=0 && HapconPileup.base(aa.charAt(0))>=0 && !rr.equals(aa);
                    if (focal) {
                        int nr=counts[HapconPileup.base(rr.charAt(0))], na=counts[HapconPileup.base(aa.charAt(0))];
                        if (nr!=0 || na!=0) {
                            double m=((Number)Array.get(map,i)).doubleValue();
                            if (!Double.isFinite(m) || (!reads.sites.isEmpty() && m<reads.sites.get(reads.sites.size()-1).map()))
                                throw new IOException("Invalid genetic map in Morgans at " + bp);
                            reads.sites.add(new Site(i,bp,m,rr.charAt(0),aa.charAt(0),nr,na));
                        }
                    } else if (coverage>1) {
                        int major=Arrays.stream(counts).max().orElseThrow();
                        reads.flankingMajor+=major;
                        reads.flankingMinor+=Arrays.stream(counts).sum()-major;
                    }
                } catch (RuntimeException|IOException ex) { throw new IOException("Read-count line "+reads.rows+". "+ex.getMessage(),ex); }
            }
        }
        return reads;
    }

    private static Object genotypeTile(Dataset gt, int start, int rows, int samples) throws IOException {
        // The official panels store signed integer GT contiguously. One full-row read
        // avoids one FileChannel request per sample in a multidimensional jHDF slice.
        if (gt instanceof io.jhdf.api.dataset.ContiguousDataset raw && raw.getDataAddress() >= 0
                && gt.getHdfFile().getUserBlockSize() == 0
                && gt.getDataType() instanceof io.jhdf.object.datatype.FixedPoint type
                && type.isSigned() && type.getBitOffset() == 0 && type.getBitPrecision() == 8 * type.getSize()
                && (type.getSize() == 1 || type.getSize() == 4)) {
            int width = type.getSize();
            int elements = Math.multiplyExact(rows, Math.multiplyExact(2, samples));
            var bytes = java.nio.ByteBuffer.allocate(Math.multiplyExact(elements, width)).order(type.getByteOrder());
            long first = Math.addExact(raw.getDataAddress(), Math.multiplyExact((long) start, 2L * samples * width));
            try (var channel = java.nio.channels.FileChannel.open(gt.getFileAsPath(), StandardOpenOption.READ)) {
                channel.position(first);
                while (bytes.hasRemaining()) {
                    if (channel.read(bytes) < 0) throw new EOFException("Incomplete contiguous GT dataset");
                }
            }
            if (width == 1) return bytes.array();
            int[] result = new int[elements];
            bytes.flip();
            bytes.asIntBuffer().get(result);
            return result;
        }
        return gt.getDataFlat(new long[]{start,0,0}, new int[]{rows,samples,2});
    }

    private static void writeSites(Dataset gt,int[] dims,List<Site> sites,Population pop,Path dir,Map<String,Object> manifest) throws IOException {
        // Retain only covered marker bits. One missing allele removes that haplotype across the aligned markers.
        BitSet incomplete=new BitSet(), wanted=(BitSet)pop.copying().clone(); wanted.or(pop.contaminating());
        BitSet[] alt=new BitSet[sites.size()];
        int tileSize=Math.max(1,Math.min(2048,4_000_000/(2*dims[1])));
        for (int m=0; m<sites.size();) {
            int start=sites.get(m).index()/tileSize*tileSize, length=Math.min(tileSize,dims[0]-start);
            Object buffer=genotypeTile(gt,start,length,dims[1]);
            while (m<sites.size() && sites.get(m).index()<start+length) {
                int offset=(sites.get(m).index()-start)*dims[1]*2;
                BitSet alleles=new BitSet();
                for (int hap=wanted.nextSetBit(0); hap>=0; hap=wanted.nextSetBit(hap+1)) {
                    int idx=offset+hap;
                    int code=buffer instanceof int[] ints ? ints[idx] : buffer instanceof byte[] bytes ? bytes[idx] : ((Number)Array.get(buffer,idx)).intValue();
                    if (code==1) alleles.set(hap);
                    else if (code==-1) incomplete.set(hap);
                    else if (code!=0) throw new IOException("Invalid phased GT at "+sites.get(m).position());
                }
                alt[m++]=alleles;
            }
        }
        int chosen=pop.copying().cardinality();
        pop.copying().andNot(incomplete); pop.contaminating().andNot(incomplete);
        if (pop.copying().cardinality()<2 || pop.contaminating().isEmpty()) throw new IOException("Insufficient complete reference haplotypes");
        try (var w=new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(dir.resolve("sites.tsv.gz"))),StandardCharsets.UTF_8))) {
            w.write("pos\tmap\tref\talt\tref_count\talt_count\tcontam_alt_freq\thaplotypes\n");
            for (int m=0; m<sites.size(); m++) {
                Site s=sites.get(m); StringBuilder haps=new StringBuilder(pop.copying().cardinality());
                for (int j=pop.copying().nextSetBit(0); j>=0; j=pop.copying().nextSetBit(j+1)) haps.append(alt[m].get(j)?'1':'0');
                alt[m].and(pop.contaminating()); double freq=(double)alt[m].cardinality()/pop.contaminating().cardinality();
                w.write(s.position()+"\t"+s.map()+"\t"+s.ref()+"\t"+s.alt()+"\t"+s.refReads()+"\t"+s.altReads()+"\t"+freq+"\t"+haps+"\n");
            }
        }
        manifest.put("copying_haplotypes",pop.copying().cardinality());
        manifest.put("incomplete_copying_haplotypes_removed",chosen-pop.copying().cardinality());
        manifest.put("contaminant_haplotypes",pop.contaminating().cardinality());
    }
}
