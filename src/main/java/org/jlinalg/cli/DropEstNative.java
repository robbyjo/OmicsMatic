/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.SortingCollection;
import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** dropEst v0.8.6 filled-BAM, no-barcode-merge, unambiguous-UMI counting. */
final class DropEstNative {
    private DropEstNative() {}
    static final String HELP="""
            dropest count --bam ALIGNED.bam [--gtf FILTERED.gtf[.gz]] --out NEW
              [--locations eiEIBA] [--velocity true] [--min-genes-before 20] [--min-genes-after 100]
              [--cell-tag CB] [--umi-tag UB] [--umi-quality-tag UQ] [--gene-tag GX]
              [--type-tag TAG --intron-value VALUE --intergenic-value VALUE] [--sort-records 250000]
              Counts distinct unambiguous UMIs on mapped non-secondary alignments. Without GTF, uses gene/type tags.
              Each result matrix has matrix.mtx, genes.tsv and barcodes.tsv. P015 used a custom filtered GTF.
            """;
    private static final Set<String> FLAGS=Set.of("bam","gtf","out","locations","velocity","min-genes-before","min-genes-after",
            "cell-tag","umi-tag","umi-quality-tag","gene-tag","type-tag","intron-value","intergenic-value","sort-records");
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length<2 || Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),FLAGS);
            return VariantScoreAnalysis.execute("dropest","count",opts,out,err,(dir,manifest,warnings)->count(opts,dir,manifest,warnings));
        } catch (Exception e) {err.println("FAIL2. "+e.getMessage()+". See dropest count --help.");return 2;}
    }

    private record Read(String cell,String gene,String umi,int mark,int qualityLength) {}
    private static final Comparator<Read> ORDER=Comparator.comparing(Read::cell).thenComparing(Read::gene).thenComparing(Read::umi);
    private static final class Codec implements SortingCollection.Codec<Read> {
        DataInputStream in; DataOutputStream out;
        public void setInputStream(InputStream stream){in=new DataInputStream(stream);}
        public void setOutputStream(OutputStream stream){out=new DataOutputStream(stream);}
        public Codec clone(){return new Codec();}
        public void encode(Read r) {
            try {out.writeByte(r.mark);out.writeUTF(r.cell);out.writeUTF(r.gene);out.writeUTF(r.umi);out.writeInt(r.qualityLength);}
            catch (IOException e){throw new UncheckedIOException(e);}
        }
        public Read decode() {
            try {int mark=in.read();return mark<0?null:new Read(in.readUTF(),in.readUTF(),in.readUTF(),mark,in.readInt());}
            catch (IOException e){throw new UncheckedIOException(e);}
        }
    }

    static int locations(String s) throws IOException {
        if (s.isEmpty()) throw new IOException("Specify at least one location");
        int mask=0;
        for (char c:s.toCharArray()) {
            int mark=switch(c) {case 'e'->1;case 'i'->2;case 'E'->5;case 'I'->6;case 'B'->3;case 'A'->7;
                default->throw new IOException("Unknown location "+c+"; expected e, i, E, I, B or A");};
            mask|=1<<mark;
        }
        return mask;
    }
    private static String tag(Map<String,String> o,String key,String fallback) throws IOException {
        String tag=o.getOrDefault(key,fallback);
        if (tag!=null && !tag.matches("[A-Za-z][A-Za-z0-9]")) throw new IOException("Invalid SAM tag for --"+key);
        return tag;
    }
    private static String stringTag(SAMRecord read,String tag) throws IOException {
        Object a=read.getAttribute(tag);
        if (a==null) return "";
        if (a instanceof String v) return v;
        throw new VariantScoreAnalysis.Unavailable("SAM tag "+tag+" has a non-string value. Select the correct string tag, or an explicitly unused --umi-quality-tag for an input with no UMI quality string");
    }
    private static DropEstAnnotation.Match tagged(SAMRecord r,String geneTag,String typeTag,String intron,String outside) throws IOException {
        String gene=stringTag(r,geneTag);
        Object type=typeTag==null?null:r.getAttribute(typeTag);
        if (gene.isEmpty() || type==null) return new DropEstAnnotation.Match(gene,DropEstAnnotation.EXON);
        if (!(type instanceof String || type instanceof Character)) throw new IOException("Read type must have SAM auxiliary type Z or A");
        int mark=type.toString().equals(intron)?DropEstAnnotation.INTRON:outside!=null && type.toString().equals(outside)
                ?DropEstAnnotation.OUTSIDE:DropEstAnnotation.EXON;
        return new DropEstAnnotation.Match(gene,mark);
    }

    private static void count(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path bam=Path.of(FollowupSupport.required(o,"bam")), gtf=o.containsKey("gtf")?Path.of(o.get("gtf")):null;
        String cb=tag(o,"cell-tag","CB"),ub=tag(o,"umi-tag","UB"),uq=tag(o,"umi-quality-tag","UQ");
        String gx=tag(o,"gene-tag","GX"),type=tag(o,"type-tag",null);
        String intron=o.get("intron-value"),outside=o.get("intergenic-value");
        if (type!=null && (intron==null || intron.isEmpty() || intron.equals(outside)))
            throw new IOException("Supply a distinct --intron-value with --type-tag");
        if (type==null && (intron!=null || outside!=null) || gtf!=null && (type!=null || o.containsKey("gene-tag")))
            throw new IOException("Use gene/read-type tag settings only in the tag-based assignment mode");
        boolean velocity=FollowupSupport.bool(o,"velocity",true);
        String code=o.getOrDefault("locations","eiEIBA");
        if (gtf==null && code.indexOf('e')<0 && code.indexOf('E')<0)
            throw new IOException("dropEst 0.8.6 requires --gtf when --locations contains neither e nor E");
        int mask=locations(code), before=FollowupSupport.integer(o,"min-genes-before",20,1,Integer.MAX_VALUE),
                after=FollowupSupport.integer(o,"min-genes-after",100,1,Integer.MAX_VALUE);
        int sortLimit=FollowupSupport.integer(o,"sort-records",250000,10,10000000);
        var annotation=gtf==null?null:new DropEstAnnotation(gtf);
        Path temp=Files.createDirectory(dir.resolve("sorting"));
        var sorted=SortingCollection.newInstance(Read.class,new Codec(),ORDER,sortLimit,temp);
        sorted.setDestructiveIteration(true);
        long records=0, unmapped=0, secondary=0, noTags=0, noGene=0, unknownChrom=0, assigned=0;
        try {
            if (!Files.exists(bam)) throw new java.nio.file.NoSuchFileException(bam.toString());
            try (var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bam)) {
                for (var r:reader) {
                    records++;
                    if (r.getReadUnmappedFlag()) {unmapped++;continue;}
                    if (r.isSecondaryAlignment()) {secondary++;continue;}
                    String cell=stringTag(r,cb),umi=stringTag(r,ub);
                    if (cell.isEmpty() || umi.isEmpty()) {noTags++;continue;}
                    if (annotation!=null && !annotation.chromosomes.contains(r.getReferenceName())) {unknownChrom++;continue;}
                    DropEstAnnotation.Match m=annotation==null?tagged(r,gx,type,intron,outside):
                            annotation.assign(r.getReferenceName(),r.getAlignmentStart(),r.getAlignmentEnd());
                    if (m.gene().isEmpty()) {noGene++;continue;}
                    if (umi.indexOf('N')>=0) throw new VariantScoreAnalysis.Unavailable(
                            "Assigned UMI contains N. Use count-original for dropEst's neighbor or seeded random N correction");
                    sorted.add(new Read(cell,m.gene(),umi,m.mark(),stringTag(r,uq).length()));assigned++;
                }
            }
            sorted.doneAdding();
            try (var iter=sorted.iterator(); var results=new DropEstMatrices(dir,mask,before,after,velocity)) {
                Read previous=null;int mark=0;
                while (iter.hasNext()) {
                    Read r=iter.next();
                    if (previous!=null && ORDER.compare(previous,r)!=0) {
                        results.molecule(previous.cell,previous.gene,mark); mark=0;
                    } else if (previous!=null && previous.qualityLength!=r.qualityLength)
                        throw new IOException("Inconsistent UMI quality length within a cell-gene-UMI group");
                    mark|=r.mark;previous=r;
                }
                if (previous!=null) results.molecule(previous.cell,previous.gene,mark);
                results.finish(manifest);
            }
        } finally {sorted.cleanup();Files.deleteIfExists(temp);}
        if (unknownChrom>0) warnings.add("Skipped "+unknownChrom+" mapped tagged alignments on chromosomes absent from the supplied GTF.");
        if (annotation==null && type==null && velocity) warnings.add("Without GTF or read-type annotations, gene-tagged reads are exonic; intron and spanning matrices have zero gene rows.");
        manifest.put("input_alignments",records);manifest.put("unmapped",unmapped);manifest.put("secondary",secondary);
        manifest.put("missing_cell_or_umi",noTags);manifest.put("missing_annotation_chromosome",unknownChrom);manifest.put("unassigned_gene",noGene);
        manifest.put("assigned_alignments",assigned);manifest.put("locations",code);manifest.put("source_version","0.8.6");
        manifest.put("min_genes_before",before);manifest.put("min_genes_after",after);
        manifest.put("input_bam_sha256",FollowupSupport.hash(bam));
        if (gtf!=null) {manifest.put("input_gtf_sha256",FollowupSupport.hash(gtf));manifest.put("gtf_has_explicit_introns",annotation.explicitIntrons);}
    }
}
