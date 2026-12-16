/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.GsonBuilder;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Version-bound Google DeepVariant germline call with indexed, single-sample BAM and FASTA inputs. */
final class DeepVariantOriginal {
    static final Set<String> OPTIONS = Set.of("out","reference","reads","region","regions-bed","model",
            "expected-version","gvcf","shards","executable","timeout");
    private static final Pattern REGION = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.-]*(?::([1-9][0-9]*)-([1-9][0-9]*))?");
    private DeepVariantOriginal() {}

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String version = FollowupSupport.required(opts,"expected-version");
        String model = FollowupSupport.required(opts,"model");
        if (!Set.of("1.4.0","1.5.0").contains(version)) throw new IOException("Choose --expected-version 1.4.0 or 1.5.0");
        if (!Set.of("WGS","WES","PACBIO").contains(model)) throw new IOException("Choose --model WGS, WES or PACBIO for the corresponding read technology");
        int shards = FollowupSupport.integer(opts,"shards",1,1,1024);
        int timeout = FollowupSupport.integer(opts,"timeout",86400,1,Integer.MAX_VALUE);
        boolean gvcf = FollowupSupport.bool(opts,"gvcf",false);
        String region = opts.get("region");
        if (region != null && opts.containsKey("regions-bed")) throw new IOException("Supply one of --region or --regions-bed");
        if (region != null) {
            var match = REGION.matcher(region);
            if (!match.matches() || (match.group(1) != null && Long.parseLong(match.group(1)) > Long.parseLong(match.group(2))))
                throw new IOException("Use CONTIG or CONTIG:START-END, with increasing positive 1-based coordinates. Use --regions-bed for other contig names");
        }
        Path reference = input(FollowupSupport.required(opts,"reference"),"indexed uncompressed FASTA");
        Path reads = input(FollowupSupport.required(opts,"reads"),"indexed, coordinate-sorted BAM");
        Path fai = input(reference+".fai","matching .fai FASTA index");
        String readsName = reads.getFileName().toString();
        boolean cram=readsName.toLowerCase(Locale.ROOT).endsWith(".cram");
        String readsAlias=cram?"reads.cram":"reads.bam", indexExt=cram?".crai":".bai";
        if (!cram && !readsName.toLowerCase(Locale.ROOT).endsWith(".bam")) throw new IOException("Supply a coordinate-sorted .bam or reference-backed .cram with the matching index");
        Path bai = Path.of(reads+indexExt);
        if (!Files.isRegularFile(bai)) bai = input(reads.resolveSibling(readsName.substring(0,readsName.lastIndexOf('.'))+indexExt).toString(),"matching alignment "+indexExt+" index");
        Path bed = opts.containsKey("regions-bed") ? input(opts.get("regions-bed"),"uncompressed three-column BED or BED with additional columns") : null;
        Map<String,Long> contigs = fastaIndex(fai);
        if (region != null) {
            var match = REGION.matcher(region);
            if (!match.matches()) throw new IOException("Invalid region");
            String name = region.split(":",2)[0];
            if (!contigs.containsKey(name) || (match.group(2)!=null && Long.parseLong(match.group(2))>contigs.get(name)))
                throw new IOException("The region is outside the FASTA index. Check the assembly, contig name and end coordinate");
        }
        Set<String> targeted=bed==null?new LinkedHashSet<>():validateBed(bed,contigs);
        if(region!=null) targeted.add(region.split(":",2)[0]);
        String executable = opts.getOrDefault("executable","run_deepvariant");
        if (executable.contains("/") || executable.contains("\\")) executable = Path.of(executable).toAbsolutePath().normalize().toString();
        Path work = Files.createDirectory(out.resolve("upstream-work"));
        Path log = out.resolve("runtime.log");
        var receipt = new LinkedHashMap<String,Object>();
        try {
            String actual = execute(List.of(executable,"--version"),work,out.resolve("version.log"),Math.min(timeout,120));
            if (!Pattern.compile("(?im)^\\s*DeepVariant version\\s+"+Pattern.quote(version)+"\\s*$").matcher(actual).find())
                throw new VariantScoreAnalysis.Unavailable("The installed launcher did not report DeepVariant "+version+". Supply --executable from the requested release. Version response: "+actual.strip());
            var identities=new LinkedHashMap<String,Identity>();
            identities.put("reference",Identity.capture(reference)); identities.put("reads",Identity.capture(reads));
            identities.put("reference_index",Identity.capture(fai)); identities.put("alignment_index",Identity.capture(bai));
            if(bed!=null) identities.put("regions_bed",Identity.capture(bed));
            // Fixed names keep arbitrary host filenames out of the vendor launcher's shell commands.
            alias(reference,work.resolve("reference.fa")); alias(fai,work.resolve("reference.fa.fai"));
            alias(reads,work.resolve(readsAlias)); alias(bai,work.resolve(readsAlias+indexExt));
            if (bed!=null) alias(bed,work.resolve("regions.bed"));
            String sample;
            try (var bam = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).referenceSequence(reference).open(work.resolve(readsAlias))) {
                if (!bam.hasIndex()) throw new IOException("Supply the coordinate-sorted alignment with its matching index");
                boolean declaredSorted=bam.getFileHeader().getSortOrder()==htsjdk.samtools.SAMFileHeader.SortOrder.coordinate;
                if (!declaredSorted) {
                    int previousReference=-1, previousPosition=-1;
                    boolean unplaced=false;
                    try(var iterator=bam.iterator()) {
                        while(iterator.hasNext()) {
                            var read=iterator.next();
                            int referenceId=read.getReferenceIndex();
                            if(referenceId<0) {unplaced=true; continue;}
                            int position=read.getAlignmentStart();
                            if(unplaced || referenceId<previousReference || (referenceId==previousReference && position<previousPosition))
                                throw new IOException("Alignment records are out of coordinate order. Coordinate-sort and reindex the BAM or CRAM");
                            previousReference=referenceId; previousPosition=position;
                        }
                    }
                }
                receipt.put("alignment_order_check",declaredSorted?"declared-coordinate-with-index":"all-records-checked");
                var samples = new LinkedHashSet<String>();
                for(var group:bam.getFileHeader().getReadGroups()) {
                    String id=group.getSample();
                    if(id==null||id.isBlank()) throw new IOException("Every input read group must provide the same nonempty SM sample name");
                    samples.add(id);
                }
                for(String name:targeted) if(bam.getFileHeader().getSequence(name)==null)
                    throw new IOException("Target contig "+name+" is missing from the alignment header. Check the reference and intervals");
                if (samples.size()!=1) throw new IOException("Provide a single-sample BAM with one distinct read-group SM name");
                sample=samples.iterator().next();
                int shared=0;
                for (var seq:bam.getFileHeader().getSequenceDictionary().getSequences()) {
                    Long n=contigs.get(seq.getSequenceName());
                    if(n!=null) {
                        if(n!=seq.getSequenceLength()) throw new IOException("BAM and FASTA contig lengths differ at "+seq.getSequenceName());
                        shared++;
                    }
                }
                if (shared==0) throw new IOException("No reference contigs match the BAM header");
                if(cram) {
                    String probe=targeted.isEmpty()?bam.getFileHeader().getSequence(0).getSequenceName():targeted.iterator().next();
                    try(var query=bam.query(probe,1,1,false)) {query.hasNext();}
                } else bam.indexing().getIndex();
            }
            var cmd = new ArrayList<>(List.of(executable,"--model_type="+model,"--ref=reference.fa","--reads="+readsAlias,
                    "--output_vcf=calls.vcf.gz","--num_shards="+shards,"--intermediate_results_dir=intermediate"));
            if (gvcf) cmd.add("--output_gvcf=calls.g.vcf.gz");
            if (region!=null || bed!=null) cmd.add("--regions="+(bed!=null?"regions.bed":region));
            execute(cmd,work,log,timeout);
            receipt.put("version",version); receipt.put("model",model); receipt.put("shards",shards); receipt.put("sample",sample);
            receipt.put("region",region); receipt.put("alignment_format",cram?"CRAM":"BAM");
            for(var entry:identities.entrySet()) {
                var id=entry.getValue(); id.verify();
                receipt.put(entry.getKey()+"_sha256",id.sha256()); receipt.put(entry.getKey()+"_bytes",id.stamp().bytes());
            }
            for (String product:gvcf?List.of("calls.vcf.gz","calls.g.vcf.gz"):List.of("calls.vcf.gz")) {
                Path path=work.resolve(product), index=work.resolve(product+".tbi");
                if(!Files.isRegularFile(path)||!Files.isRegularFile(index)) throw new IOException("DeepVariant did not produce "+product+" and its tabix index. Check the original runtime and disk space");
                long count=validateCalls(path,sample,contigs);
                if(count==0) warnings.add(product+" contains no records. Check the requested interval and aligned read coverage.");
                receipt.put(product+"_records",count); receipt.put(product+"_sha256",FollowupSupport.hash(path));
                receipt.put(product+".tbi_sha256",FollowupSupport.hash(index));
                Files.move(path,out.resolve(product)); Files.move(index,out.resolve(product+".tbi"));
            }
            try(var reader=Files.newBufferedReader(log)) {
                String line;
                while((line=reader.readLine())!=null) {
                    if(line.contains("WARNING") || line.contains("Warning:")) {
                        warnings.add("The original DeepVariant runtime emitted warnings. Review runtime.log for source diagnostics."); break;
                    }
                }
            }
            Files.writeString(out.resolve("runtime.json"),new GsonBuilder().setPrettyPrinting().create().toJson(receipt)+"\n");
            manifest.put("upstream",receipt);
        } finally {
            try(var paths=Files.walk(work)) {
                for(Path p:paths.sorted(Comparator.reverseOrder()).toList()) Files.deleteIfExists(p);
            }
        }
    }

    private record Stamp(Path resolved,long bytes,java.nio.file.attribute.FileTime modified,Object fileKey) {
        static Stamp read(Path file) throws IOException {
            Path real=file.toRealPath();
            var attrs=Files.readAttributes(real,java.nio.file.attribute.BasicFileAttributes.class);
            return new Stamp(real,attrs.size(),attrs.lastModifiedTime(),attrs.fileKey());
        }
    }

    private record Identity(Path file,Stamp stamp,String sha256) {
        static Identity capture(Path file) throws IOException {
            var id=new Identity(file,Stamp.read(file),FollowupSupport.hash(file));
            id.verify();
            return id;
        }

        void verify() throws IOException {
            if(!stamp.equals(Stamp.read(file))) throw new IOException("An input changed while DeepVariant was reading it. Restore stable reference, alignment and index files and retry");
        }
    }

    private static Path input(String name,String role) throws IOException {
        Path p=Path.of(name).toAbsolutePath().normalize();
        if(!Files.isRegularFile(p)||!Files.isReadable(p)) throw new VariantScoreAnalysis.Unavailable("Provide a readable "+role+": "+p);
        if(Files.size(p)==0) throw new IOException("Empty "+role+": "+p);
        return p;
    }

    private static void alias(Path input,Path dest) throws IOException {
        try { Files.createSymbolicLink(dest,input.toRealPath()); }
        catch (IOException|UnsupportedOperationException noSymlink) {
            try { Files.createLink(dest,input.toRealPath()); }
            catch (IOException|UnsupportedOperationException noHardlink) {
                throw new VariantScoreAnalysis.Unavailable("Cannot link the input into private run storage. Enable filesystem symbolic links or use an output directory on the same hard-link-capable filesystem as the inputs");
            }
        }
    }

    private static Map<String,Long> fastaIndex(Path file) throws IOException {
        var dict=new LinkedHashMap<String,Long>();
        try(var reader=Files.newBufferedReader(file)) {
            String line;
            while((line=reader.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length<5 || f[0].isBlank() || Long.parseLong(f[1])<1 || dict.putIfAbsent(f[0],Long.parseLong(f[1]))!=null)
                    throw new IOException("Invalid FASTA index. Rebuild the .fai for the supplied uncompressed FASTA");
            }
        }
        return dict;
    }

    private static Set<String> validateBed(Path bed,Map<String,Long> contigs) throws IOException {
        var names=new LinkedHashSet<String>();
        try(var reader=Files.newBufferedReader(bed)) {
            String line;
            while((line=reader.readLine())!=null) {
                if(line.isBlank()||line.startsWith("#")||line.startsWith("track ")||line.startsWith("browser ")) continue;
                String[] f=line.split("\t",4);
                if(f.length<3 || !contigs.containsKey(f[0])) throw new IOException("BED needs tab-delimited reference contig, zero-based start and half-open end matching the FASTA");
                long start=Long.parseLong(f[1]),end=Long.parseLong(f[2]);
                if(start<0||end<=start||end>contigs.get(f[0])) throw new IOException("BED interval outside reference bounds: "+f[0]+":"+start+"-"+end);
                names.add(f[0]);
            }
        }
        if(names.isEmpty()) throw new IOException("BED contains no intervals");
        return names;
    }

    private static long validateCalls(Path path,String sample,Map<String,Long> contigs) throws IOException {
        long count=0;
        try(var vcf=new VCFFileReader(path,true);var records=vcf.iterator()) {
            if(!vcf.getFileHeader().getGenotypeSamples().equals(List.of(sample))) throw new IOException("The output VCF sample disagrees with the input BAM");
            while(records.hasNext()) {
                var v=records.next();
                if(!contigs.containsKey(v.getContig())||v.getStart()<1||v.getEnd()>contigs.get(v.getContig())||v.getEnd()<v.getStart())
                    throw new IOException("Output record is outside the supplied reference");
                if(count==0) {
                    try(var query=vcf.query(v.getContig(),v.getStart(),v.getStart())) {
                        if(!query.hasNext()) throw new IOException("Output tabix index did not recover its first record");
                    }
                }
                count++;
            }
        }
        return count;
    }

    private static String execute(List<String> cmd,Path work,Path log,int seconds) throws Exception {
        Process p;
        try { p=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch(IOException e) { throw new VariantScoreAnalysis.Unavailable("Cannot start DeepVariant. Set --executable to the installed release's run_deepvariant launcher with its trained models"); }
        try {
            if(!p.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("DeepVariant exceeded "+seconds+" seconds. Check resources and increase --timeout for larger regions");
        } finally {
            if(p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly(); p.waitFor();
            }
        }
        String text;
        try(var f=new RandomAccessFile(log.toFile(),"r")) {
            byte[] bytes=new byte[(int)Math.min(8192,f.length())]; f.seek(f.length()-bytes.length);
            f.readFully(bytes);text=new String(bytes,StandardCharsets.UTF_8);
        }
        if(p.exitValue()!=0) {
            String diagnostic="DeepVariant exited "+p.exitValue()+". Verify matching input indexes, release models and available memory. "+text.strip();
            String lower=text.toLowerCase(Locale.ROOT);
            boolean modelMissing=(lower.contains("model files")||lower.contains("model.ckpt")||lower.contains("checkpoint")) &&
                    (lower.contains("not found")||lower.contains("do not exist")||lower.contains("no such file")||lower.contains("missing")||lower.contains("failed to find"));
            if(p.exitValue()==3||modelMissing||text.contains("ModuleNotFoundError:")||text.contains("command not found"))
                throw new VariantScoreAnalysis.Unavailable(diagnostic);
            throw new IOException(diagnostic);
        }
        return text;
    }
}
