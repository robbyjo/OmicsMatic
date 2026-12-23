/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import org.jlinalg.sequence.FastaIndexes;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Historical CrossMap 0.2.7 VCF projection of human PLINK arrays for R047. */
final class ArrayLift {
    private ArrayLift() {}
    private static final Pattern CHR = Pattern.compile("(chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M))\\.vcf(?:\\.gz)?");
    private static final Pattern BASES = Pattern.compile("[ACGTNacgtn]+");
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private enum Status { MAPPED, NO_HIT, MULTIPLE_BLOCKS, REF_EQUALS_ALT }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path path = Path.of(FollowupSupport.required(options,"input")).toAbsolutePath().normalize();
        boolean batch = Files.isDirectory(path);
        Map<String,Pin> files = new LinkedHashMap<>();
        if (batch) {
            for (var entry : chromosomes(path).entrySet()) files.put(entry.getKey(), Pin.read(entry.getValue()));
            if (files.isEmpty()) throw new Unavailable("No chr1.vcf through chr22.vcf, chrX.vcf, chrY.vcf or chrM.vcf found");
        } else files.put("single",Pin.read(path));
        var chain = input(options,"chain");
        var target = input(options,"target");
        var fai = Pin.read(Path.of(target.path()+".fai"));
        var index = new GwasLiftoverIndex(chain.path());
        manifest.put("crossmap_profile","0.2.7");
        manifest.put("chain_sha256",chain.sha256());
        manifest.put("target_sha256",target.sha256());
        manifest.put("target_index_sha256",fai.sha256());
        manifest.put("input_files",files.size());
        manifest.put("chain_blocks",index.summary.blocks());
        var totals = new Totals();
        Path mapped = batch ? Files.createDirectory(dir.resolve("mapped")) : dir;
        Path unmapped = batch ? Files.createDirectory(dir.resolve("unmapped")) : dir;
        var verified = FastaIndexes.verified(target.path(),fai.path());
        try (var fasta = new IndexedFastaSequenceFile(target.path(),verified);
             var mt = output(dir,"mitochondrial.tsv","input","record","id","source_pos","source_ref",
                     "chain_source_length","target_length","lifted_pos","lifted_ref","status","unchanged_pos_ref","unchanged_pos_check");
             var audit = output(dir,"records.tsv","input","record","id","source_chrom","source_pos","source_ref",
                    "alt","blocks","chain_id","target_chrom","target_pos","target_ref","strand","status","review")) {
            String header = null;
            for (var file : files.entrySet()) {
                String label = file.getKey();
                manifest.put("input_"+label+"_sha256",file.getValue().sha256());
                header = lift(file.getValue().path(), batch ? label : null, header, index, fasta,
                        mapped.resolve(batch ? label+".vcf" : "mapped.vcf"),
                        unmapped.resolve(batch ? label+".vcf" : "unmapped.vcf"),audit,mt,totals);
            }
        }
        if (batch && !chromosomes(path).keySet().equals(files.keySet()))
            throw new IOException("Split VCF roster changed during projection");
        for (var file : files.values()) file.check();
        chain.check();
        target.check();
        fai.check();
        totals.finish(dir,manifest,warnings);
    }

    private static Map<String,Path> chromosomes(Path directory) throws IOException {
        var result = new TreeMap<String,Path>(Comparator.comparingInt(name -> switch (name) {
            case "chrX" -> 23; case "chrY" -> 24; case "chrM" -> 26;
            default -> Integer.parseInt(name.substring(3));
        }));
        try (var list = Files.list(directory)) {
            for (Path p : (Iterable<Path>)list::iterator) {
                String name = p.getFileName().toString();
                if (!name.toLowerCase(Locale.ROOT).matches(".*\\.vcf(?:\\.gz|\\.bgz)?")) continue;
                var m = CHR.matcher(name);
                if (!m.matches() || result.putIfAbsent(m.group(1),p)!=null)
                    throw new IOException("Use one chrN.vcf or chrN.vcf.gz per R047 chromosome. Remove duplicate or unexpected VCF names");
            }
        }
        return result;
    }

    private static String lift(Path path, String split, String expected, GwasLiftoverIndex index,
                               IndexedFastaSequenceFile fasta, Path yes, Path no, TableWriter audit, TableWriter mt, Totals totals)
            throws IOException {
        String label = split == null ? "single" : split;
        String header = null;
        boolean withChr = false, version = false;
        long record = 0;
        int samples = 0;
        try (var reader = FollowupSupport.textReader(path);
             var mapped = Files.newBufferedWriter(yes); var unmapped = Files.newBufferedWriter(no)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                if (header == null) {
                    if (!version) {
                        if (!line.matches("##fileformat=VCFv4[.][0-9]+"))
                            throw new IOException("Begin "+label+" with a VCF 4.x fileformat declaration");
                        version = true;
                    } else if (line.startsWith("##fileformat=")) {
                        throw new IOException("Repeated VCF version declaration in "+label);
                    }
                    if (!line.startsWith("##")) {
                        if (!line.startsWith(COLUMNS)) throw new IOException("Require standard VCF header with sample IDs");
                        header = line;
                        if (expected != null && !expected.equals(header))
                            throw new IOException("Split VCF sample IDs or order differ in "+label);
                        var unique = new HashSet<String>();
                        for (String id : header.substring(COLUMNS.length()).split("\t",-1))
                            if (id.isBlank() || !unique.add(id)) throw new IOException("Missing or repeated sample ID in "+label);
                        samples = unique.size();
                        // Retain original metadata. Identify the independent writer without disclosing local paths.
                        mapped.write("##OmicsMaticProjection=CrossMap-0.2.7-array-vcf\n");
                    }
                    mapped.write(line+"\n");
                    unmapped.write(line+"\n");
                    continue;
                }
                record++;
                // Retain the INFO, FORMAT and sample suffix verbatim. Do not materialize a string per genotype.
                String[] f = line.split("\t",8);
                if (f.length!=8 || f[0].isBlank() || f[0].startsWith("#") || f[2].isBlank()
                        || !BASES.matcher(f[3]).matches() || f[5].isEmpty() || f[6].isEmpty()
                        || split!=null && !split.equals(f[0])) throw invalid(label,record);
                String[] alts = f[4].split(",",-1);
                for (String allele : alts) if (!BASES.matcher(allele).matches()) throw invalid(label,record);
                checkCalls(f[7],samples,alts.length,label,record);
                long start = positive(f[1],"VCF POS at "+label+" record "+record)-1L;
                long end = start + f[3].length();
                // In 0.2.7 the prefix flag becomes sticky, including on a rejected record.
                boolean prefix = f[0].startsWith("chr");
                withChr |= prefix;
                String chrom = prefix ? f[0] : "chr"+f[0];
                var hits = index.project(chrom,start,end);
                Status status;
                String dest="", ref="", strand="";
                long pos=0;
                var flags = new ArrayList<String>();
                if (hits.size()!=1) {
                    status = hits.isEmpty() ? Status.NO_HIT : Status.MULTIPLE_BLOCKS;
                } else {
                    var hit = hits.get(0);
                    String contig = hit.chrom();
                    if (!fasta.getIndex().hasIndexEntry(contig)
                            || fasta.getIndex().getIndexEntry(contig).getSize()!=index.summary.toLengths().get(contig))
                        throw new IOException("Target FASTA lacks "+contig+" or its length differs from the chain");
                    dest = withChr ? contig : contig.replace("chr","");
                    pos = hit.start()+1;
                    strand = hit.reverse() ? "-" : "+";
                    ref = fasta.getSubsequenceAt(contig,pos,hit.end()).getBaseString().toUpperCase(Locale.ROOT);
                    if (ref.length()!=hit.end()-hit.start()) throw new IOException("Incomplete FASTA read for "+label);
                    if (hit.reverse()) flags.add("REVERSE_ALT_UNCHANGED");
                    if (hit.coveredStart()!=start || hit.coveredEnd()!=end) flags.add("CLIPPED_REF");
                    if (!ref.equals(f[3])) flags.add("REF_CHANGED");
                    if (ref.indexOf('N')>=0) flags.add("AMBIGUOUS_REF");
                    if (alts.length>1 && Arrays.asList(alts).contains(ref)) flags.add("REF_IN_ALT_LIST");
                    // This release compares the entire ALT field, even for multiallelic records.
                    status = ref.equals(f[4]) ? Status.REF_EQUALS_ALT : Status.MAPPED;
                }
                if (status == Status.MAPPED) {
                    mapped.write(dest+"\t"+pos+"\t"+f[2]+"\t"+ref+"\t"+f[4]+"\t"+f[5]+"\t"+f[6]+"\t");
                    mapped.write(f[7]);
                    mapped.write('\n');
                } else {
                    unmapped.write(line);
                    unmapped.write('\n');
                }
                audit.printRecord(label,record,f[2],f[0],f[1],f[3],f[4],hits.size(),hits.size()==1?hits.get(0).chain():"",
                        dest,pos==0?"":pos,ref,strand,status,flags.isEmpty()?"":String.join(",",flags));
                if (chrom.equals("chrM") || chrom.equals("chrMT")) {
                    // A chrM label alone does not identify the source mitochondrial assembly.
                    long size = fasta.getIndex().hasIndexEntry("chrM")
                            ? fasta.getIndex().getIndexEntry("chrM").getSize() : 0;
                    long sourceSize = index.summary.fromLengths().getOrDefault(chrom,0L);
                    String same = "", check = size==0 ? "ABSENT_CHRM" : "OUT_OF_RANGE";
                    if (end<=size) {
                        same = fasta.getSubsequenceAt("chrM",start+1,end).getBaseString().toUpperCase(Locale.ROOT);
                        check = same.equalsIgnoreCase(f[3]) ? "MATCH" : "DIFFERENT";
                    }
                    mt.printRecord(label,record,f[2],f[1],f[3],sourceSize==0?"":sourceSize,size==0?"":size,
                            pos==0?"":pos,ref,status,same,check);
                    totals.mitochondrial++;
                    if (status!=Status.MAPPED) totals.mtRejected++;
                    if (check.equals("MATCH")) totals.mtMatched++;
                    if (sourceSize==16571 && size==16569) totals.legacy=true;
                }
                totals.add(status,flags);
            }
        }
        if (header==null || record==0) throw new IOException("Missing header or no array records in "+label);
        return header;
    }

    private static IOException invalid(String label, long record) {
        return new IOException("Check VCF fields, chromosome, sample count and GT allele numbers in "+label+" record "+record);
    }

    private static void checkCalls(String suffix,int samples,int alternatives,String label,long record) throws IOException {
        int info = suffix.indexOf('\t');
        if (info<=0 || !suffix.startsWith("\tGT\t",info)) throw invalid(label,record);
        int i=info+4, count=0;
        while (i<suffix.length()) {
            int copies=0;
            while (true) {
                if (++copies>2 || i>=suffix.length()) throw invalid(label,record);
                if (suffix.charAt(i)=='.') i++;
                else {
                    int start=i;
                    long allele=0;
                    while (i<suffix.length() && suffix.charAt(i)>='0' && suffix.charAt(i)<='9') {
                        allele=allele*10+(suffix.charAt(i++)-'0');
                        if (allele>alternatives) throw invalid(label,record);
                    }
                    if (i==start) throw invalid(label,record);
                }
                if (i==suffix.length() || suffix.charAt(i)=='\t') break;
                char sep=suffix.charAt(i++);
                if (sep!='/' && sep!='|') throw invalid(label,record);
            }
            count++;
            if (i<suffix.length() && ++i==suffix.length()) throw invalid(label,record);
        }
        if (count!=samples) throw invalid(label,record);
    }

    private static final class Totals {
        private final EnumMap<Status,Long> counts=new EnumMap<>(Status.class);
        private final Map<String,Long> reviews=new TreeMap<>();
        private long flagged, mitochondrial, mtRejected, mtMatched;
        private boolean legacy;

        void add(Status status,List<String> flags) {
            counts.merge(status,1L,Long::sum);
            if (status==Status.MAPPED && !flags.isEmpty()) {
                flagged++;
                for (String flag:flags) reviews.merge(flag,1L,Long::sum);
            }
        }

        void finish(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
            long total=counts.values().stream().mapToLong(Long::longValue).sum();
            long mapped=counts.getOrDefault(Status.MAPPED,0L);
            manifest.put("records",total);
            manifest.put("mapped",mapped);
            manifest.put("mapped_needing_review",flagged);
            try (var table=output(dir,"summary.tsv","metric","count")) {
                table.printRecord("TOTAL",total);
                for (var k:Status.values()) table.printRecord(k,counts.getOrDefault(k,0L));
                table.printRecord("MAPPED_NEEDING_REVIEW",flagged);
                table.printRecord("MITOCHONDRIAL",mitochondrial);
                table.printRecord("MITOCHONDRIAL_REJECTED",mtRejected);
                table.printRecord("MITOCHONDRIAL_UNCHANGED_REF_MATCH",mtMatched);
                table.printRecord("NON_MITOCHONDRIAL_REJECTED",total-mapped-mtRejected);
                for (var e:reviews.entrySet()) table.printRecord(e.getKey(),e.getValue());
            }
            warnings.add("Review records.tsv before genotype concordance. "+mapped+" of "+total+" records mapped. "
                    +(total-mapped)+" rejected records retain source coordinates. "+flagged+" mapped records have review flags.");
            if (mitochondrial>0) {
                warnings.add("Check the mitochondrial assembly in mitochondrial.tsv before using chrM or MT calls. "
                        +(legacy ? "A 16,571-base source chain and 16,569-base target can indicate the older hg19 chrM versus rCRS. " : "")
                        +mtRejected+" of "+mitochondrial+" mitochondrial records were rejected. At unchanged positions "
                        +mtMatched+" source REF alleles match target chrM. This diagnostic does not establish the source "
                        +"assembly or modify either output. Verify the original reference accession and chain.");
            }
            warnings.add("CrossMap 0.2.7 keeps ALT, GT and original contig metadata even when REF or strand changes. "
                    +"Check allele coding, clipped intervals and target contigs. Sort, compress and index separately. "
                    +"Keep genotype files and sample IDs private.");
        }
    }
}
