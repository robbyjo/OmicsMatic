/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.hapne.HapNeRegions;
import org.jlinalg.hapne.HapNeRegions.Arm;
import static org.jlinalg.cli.FollowupSupport.*;

final class HapNeVcf {
    private HapNeVcf() {}
    private static final String HEADER="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    private static final class ArmFile implements Closeable {
        final BufferedWriter writer;
        long seen,retained,notSnp,lowMaf,uncalled,unphased,missing;
        ArmFile(Path dir,Arm arm,List<String> ids) throws IOException {
            writer=new BufferedWriter(new OutputStreamWriter(new BlockCompressedOutputStream(dir.resolve(arm.name()+".vcf.gz").toFile()),StandardCharsets.UTF_8));
            try {
                writer.write("##fileformat=VCFv4.2\n##contig=<ID="+arm.chromosome()+">\n");
                writer.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
                writer.write(HEADER+"\t"+String.join("\t",ids)+"\n");
            } catch (IOException e) {writer.close();throw e;}
        }
        public void close() throws IOException { writer.close(); }
    }
    private static final class Output implements Closeable {
        final Map<Arm,ArmFile> files=new LinkedHashMap<>();
        public void close() throws IOException {
            IOException error=null;
            for (ArmFile arm : files.values()) try {arm.close();} catch (IOException e) {
                if (error==null) error=e; else error.addSuppressed(e);
            }
            if (error!=null) throw error;
        }
    }
    private record Axis(boolean[] included,List<String> names) {}

    static Set<String> readKeep(Path path) throws IOException {
        var selected=new HashSet<String>();
        boolean first=true;
        try (var r=IbdSegments.reader(path)) {
            for (String line; (line=r.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] f=line.strip().split("\\s+");
                if (first && (Arrays.equals(f,new String[]{"#IID"}) || Arrays.equals(f,new String[]{"#FID","IID"}))) {first=false;continue;}
                first=false;
                if (f.length!=1 && (f.length!=2 || !f[0].equals("0")))
                    throw new IOException("--keep requires one IID per line, or FID 0 and IID as in PLINK --const-fid");
                if (!selected.add(f[f.length-1])) throw new IOException("Duplicate --keep IID "+f[f.length-1]);
            }
        }
        return selected;
    }

    private static Axis samples(BufferedReader in,Set<String> keep,List<String> warnings) throws IOException {
        String line=in.readLine();
        if (line==null || !line.startsWith("##fileformat=VCFv")) throw new IOException("Expected a VCF fileformat header");
        do {line=in.readLine();} while (line!=null && line.startsWith("##"));
        if (line==null || !line.startsWith(HEADER+"\t")) throw new IOException("Expected a VCF header with sample genotypes");
        String[] ids=line.substring(HEADER.length()+1).split("\t",-1);
        boolean[] selected=new boolean[ids.length];
        var names=new ArrayList<String>();
        var seen=new HashSet<String>();
        for (int i=0;i<ids.length;i++) {
            if (ids[i].isBlank() || !seen.add(ids[i])) throw new IOException("Empty or duplicated VCF sample ID");
            if (keep==null || keep.contains(ids[i])) {selected[i]=true;names.add(ids[i]);}
        }
        if (names.isEmpty()) throw new IOException("No selected VCF samples. Check --keep IIDs");
        if (keep!=null && keep.size()!=names.size()) warnings.add((keep.size()-names.size())+" requested sample IDs were absent from the VCF.");
        return new Axis(selected,names);
    }

    static void split(Map<String,String> opts,List<Arm> arms,Path output,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path vcf=HapNeCli.file(required(opts,"vcf"));
        double threshold=number(opts,"min-maf",0.01);
        if (threshold<0 || threshold>0.5) throw new IOException("--min-maf must be in [0,0.5]");
        var hashes=new LinkedHashMap<String,String>();
        hashes.put("vcf",hash(vcf));
        Set<String> keep=null;
        if (opts.containsKey("keep")) {
            Path file=HapNeCli.file(required(opts,"keep"));
            hashes.put("keep",hash(file));keep=readKeep(file);
        }
        manifest.put("input_sha256",hashes);
        manifest.put("minimum_maf",threshold);
        var byChrom=HapNeRegions.byChromosome(arms);
        Path dir=Files.createDirectory(output.resolve("vcf"));
        long outside=0,rows=0,retained=0,unphased=0,missing=0;
        int empty=0;
        try (var in=IbdSegments.reader(vcf); var writers=new Output()) {
            Axis axis=samples(in,keep,warnings);
            manifest.put("input_samples",axis.included().length);manifest.put("retained_samples",axis.names().size());
            for (Arm arm : arms) writers.files.put(arm,new ArmFile(dir,arm,axis.names()));
            int[] last=new int[23];
            for (String line; (line=in.readLine())!=null;) {
                rows++;
                String[] f=line.split("\t",10);
                if (f.length!=10) throw new IOException("Incomplete VCF record "+rows);
                int chr=HapNeRegions.autosome(f[0]),pos=Integer.parseInt(f[1]);
                if (pos<1) throw new IOException("Invalid VCF position at record "+rows);
                if (chr==0) {outside++;continue;}
                if (pos<last[chr]) throw new IOException("VCF positions must be ordered within chromosome "+chr);
                last[chr]=pos;
                Arm selected=null;
                for (Arm arm : byChrom.getOrDefault(chr,List.of())) if (arm.contains(pos,pos)) {selected=arm;break;}
                if (selected==null) {outside++;continue;}
                writeVariant(writers.files.get(selected),f,axis,chr,threshold);
            }
            try (var stats=Files.newBufferedWriter(output.resolve("arm-variants.tsv"))) {
                stats.write("arm\tin_range\tretained\tfiltered_alleles\tbelow_maf\tno_calls\tunphased_het_calls\tmissing_calls\n");
                for (var entry : writers.files.entrySet()) {
                    ArmFile a=entry.getValue();
                    if (a.retained==0) empty++;
                    retained+=a.retained;unphased+=a.unphased;missing+=a.missing;
                    stats.write(entry.getKey().name()+"\t"+a.seen+"\t"+a.retained+"\t"+a.notSnp+"\t"+a.lowMaf+"\t"+a.uncalled+"\t"+a.unphased+"\t"+a.missing+"\n");
                }
            }
        }
        manifest.put("input_records",rows);manifest.put("outside_arm_records",outside);manifest.put("retained_records",retained);
        if (empty>0) warnings.add(empty+" arms contain no retained variants. Check genome build and study coverage before estimating population size.");
        if (unphased+missing>0) warnings.add("Retained genotypes include "+unphased+" unphased heterozygotes and "+missing+" missing genotypes. Phase and resolve missing calls before hap-IBD detection.");
    }

    private static void writeVariant(ArmFile output,String[] f,Axis axis,int chr,double threshold) throws IOException {
        output.seen++;
        if (f[3].length()!=1 || f[4].length()!=1 || f[3].equals(".") || f[4].equals(".") || f[3].equals("*") || f[4].equals("*")) {
            output.notSnp++;
            return;
        }
        if (!f[8].equals("GT") && !f[8].startsWith("GT:")) throw new IOException("The FORMAT must start with GT at "+chr+":"+f[1]);
        String data=f[9];
        StringBuilder calls=new StringBuilder(4*axis.names().size());
        long ac=0,an=0,unphased=0,missing=0;
        int start=0;
        for (int i=0;i<axis.included().length;i++) {
            int tab=data.indexOf('\t',start);
            if ((tab<0)!=(i==axis.included().length-1)) throw new IOException("VCF sample count differs from header at "+chr+":"+f[1]);
            int end=tab<0?data.length():tab;
            if (axis.included()[i]) {
                int stop=start;
                while (stop<end && data.charAt(stop)!=':') stop++;
                int width=stop-start;
                calls.append('\t');
                if (width==1 && data.charAt(start)=='.') {
                    calls.append("./.");missing++;
                } else {
                    if (width!=3) throw invalidGt(chr,f[1]);
                    char a=data.charAt(start),phase=data.charAt(start+1),b=data.charAt(start+2);
                    if (phase!='|' && phase!='/') throw invalidGt(chr,f[1]);
                    if (a=='.' && b=='.') missing++;
                    else {
                        if ((a!='0' && a!='1') || (b!='0' && b!='1')) throw invalidGt(chr,f[1]);
                        ac+=(a-'0')+(b-'0');an+=2;
                        if (phase=='/' && a!=b) unphased++;
                    }
                    calls.append(a).append(phase).append(b);
                }
            }
            start=end+1;
        }
        if (an==0) {output.uncalled++;return;}
        if (Math.min(ac,an-ac)/(double)an<threshold) {output.lowMaf++;return;}
        output.retained++;output.unphased+=unphased;output.missing+=missing;
        output.writer.write(chr+"\t"+f[1]+"\t"+f[2]+"\t"+f[3]+"\t"+f[4]+"\t.\t.\t.\tGT");
        output.writer.append(calls);output.writer.write('\n');
    }

    private static IOException invalidGt(int chr,String position) {
        return new IOException("Expected diploid biallelic GT or a fully missing call at "+chr+":"+position+". Resolve haploid, half-called or invalid genotypes before splitting");
    }
}
