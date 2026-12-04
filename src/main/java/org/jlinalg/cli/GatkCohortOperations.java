/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalList;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.GatkToolsCli.*;

/** Recalibration of human sequencing reads and joint genotyping of indexed single-sample gVCFs. */
final class GatkCohortOperations {
    private GatkCohortOperations() {}

    static final Map<String,Set<String>> OPTIONS = Map.of(
        "bqsr-train",Set.of("input","reference","known-sites-list","region"),
        "bqsr-apply",Set.of("input","reference","recal-table","region"),
        "genomicsdb-import",Set.of("reference","inputs-list","region","batch-size"),
        "genotype-genomicsdb",Set.of("reference","workspace","ploidy","call-confidence","allow-old-rms-mq"));

    static final Map<String,String> JARS = Map.of(
        "4.0.12.0","3c21cf324e6e01fb1312b4925d775702c626a730728ff0af5b7ff01be25b1d4d",
        "4.1.9.0","708fbd5b239d7b837c85c7fc698325d8c8760e969d93350f39cb514bc45d33b8",
        "4.2.2.0","c752e191194b33cd15be311873437f6ab6e6f4beb6a2df1b2802332e824b2931",
        "4.7.0.0",JAR_SHA256);

    static void run(String method, Map<String,String> opts, List<String> base, Path dir, Path fasta,
                    SAMSequenceDictionary dictionary, Map<String,String> inputs, Map<String,Object> session,
                    List<String> warnings, int timeout) throws Exception {
        var command = new ArrayList<>(base);
        var metrics = new LinkedHashMap<String,Object>();
        String version = opts.getOrDefault("gatk-version","4.7.0.0");
        switch (method) {
            case "bqsr-train", "bqsr-apply" -> {
                Path bam = input(required(opts,"input"),inputs);
                List<String> samples = validateBam(bam,dictionary,inputs);
                metrics.put("sample",samples.get(0));
                boolean train = method.equals("bqsr-train");
                command.addAll(List.of(train ? "BaseRecalibrator" : "ApplyBQSR","-R",fasta.toString(),"-I",bam.toString()));
                Interval interval = null;
                if (opts.containsKey("region")) {
                    interval = region(opts.get("region"),dictionary);
                    addInterval(command,dir,dictionary,interval);
                }
                if (train) {
                    var sites = listedInputs(required(opts,"known-sites-list"),inputs);
                    for (Path vcf : sites) {
                        indexVcf(vcf,inputs);
                        try (var reader = new VCFFileReader(vcf,true)) {
                            var contigs = reader.getFileHeader().getSequenceDictionary();
                            if (contigs != null && !contigs.isEmpty()) dictionary(contigs,dictionary);
                        }
                        command.addAll(List.of("--known-sites",vcf.toString()));
                    }
                    Path report = dir.resolve("recalibration.table");
                    command.addAll(List.of("-O",report.toString()));
                    checked(command,dir,"base-recalibrator",timeout,session);
                    long observations = reportObservations(report);
                    metrics.put("known_site_resources",sites.size());
                    metrics.put("substitution_observations",observations);
                    if (observations == 0) warnings.add("The model has zero substitution observations. Check coverage, read groups and training intervals before applying it.");
                } else {
                    Path report = input(required(opts,"recal-table"),inputs);
                    if (reportObservations(report)==0) warnings.add("The supplied training table has zero substitution observations. Inspect the training configuration.");
                    Path result = dir.resolve("recalibrated.bam");
                    command.addAll(List.of("--bqsr-recal-file",report.toString(),"--create-output-bam-index","true","-O",result.toString()));
                    checked(command,dir,"apply-bqsr",timeout,session);
                    compareBams(bam,result,interval,metrics);
                    if (Long.valueOf(0).equals(metrics.get("changed_quality_reads")))
                        warnings.add("No retained read changed base quality. Check the training coverage and the reported quality distribution.");
                }
            }
            case "genomicsdb-import" -> {
                String regionText = required(opts,"region");
                Interval interval = region(regionText,dictionary);
                var files = listedInputs(required(opts,"inputs-list"),inputs);
                var sampleMap = new TreeMap<String,String>();
                for (Path vcf : files) {
                    indexVcf(vcf,inputs);
                    var summary = scanVcf(vcf,dictionary,true,-1);
                    if (summary.samples().size()!=1) throw new IOException("GenomicsDBImport requires one sample per gVCF: "+vcf);
                    String sample = summary.samples().get(0);
                    if (sample.isBlank() || sample.contains("\t") || vcf.toString().contains("\t") || vcf.toString().contains("\n"))
                        throw new IOException("Invalid sample or path for a tab-separated GenomicsDB sample map");
                    if (sampleMap.putIfAbsent(sample,vcf.toString())!=null) throw new IOException("Duplicate gVCF sample: "+sample);
                }
                Path map = dir.resolve("sample-map.tsv"), db = dir.resolve("genomicsdb");
                try (var writer = Files.newBufferedWriter(map)) {
                    for (var e : sampleMap.entrySet()) writer.write(e.getKey()+"\t"+e.getValue()+"\n");
                }
                command.addAll(List.of("GenomicsDBImport","--genomicsdb-workspace-path",db.toString(),
                    "--sample-name-map",map.toString(),"--batch-size",Integer.toString(integer(opts,"batch-size",50,0,100000))));
                addInterval(command,dir,dictionary,interval);
                checked(command,dir,"genomicsdb-import",timeout,session);
                Object meta = SimpleJson.parse(Files.readString(db.resolve("callset.json")));
                if (!(meta instanceof Map<?,?> m) || !(m.get("callsets") instanceof List<?> callsets)) throw new IOException("Invalid GenomicsDB callset map");
                var observed = new HashSet<String>();
                for (Object callset:callsets) {
                    if (!(callset instanceof Map<?,?> row) || !(row.get("sample_name") instanceof String name) || !observed.add(name))
                        throw new IOException("Invalid GenomicsDB sample metadata");
                }
                if (!observed.equals(sampleMap.keySet())) throw new IOException("Imported sample identities differ");
                var metadata = new LinkedHashMap<String,Object>();
                metadata.put("schema",1); metadata.put("edition",version); metadata.put("region",regionText);
                metadata.put("reference_sha256",inputs.get(fasta.toString())); metadata.put("samples",List.copyOf(sampleMap.keySet()));
                metadata.put("files",workspaceFiles(db));
                Files.writeString(dir.resolve("workspace.yaml"),new Yaml().dump(metadata));
                metrics.put("imported_samples",observed.size()); metrics.put("interval",regionText);
                warnings.add("The GenomicsDB workspace contains intermediate evidence. Run genotype-genomicsdb on this completed directory to obtain joint variant calls.");
            }
            case "genotype-genomicsdb" -> {
                Path bundle = Path.of(required(opts,"workspace")).toAbsolutePath().normalize(), db=bundle.resolve("genomicsdb");
                Path receipt=input(bundle.resolve("workspace.yaml").toString(),inputs);
                var limits=new LoaderOptions();
                limits.setAllowDuplicateKeys(false);
                Object metadata;
                try (var stream=Files.newBufferedReader(receipt)) {
                    metadata=new Yaml(new SafeConstructor(limits)).load(stream);
                }
                if (!(metadata instanceof Map<?,?> data) || !Integer.valueOf(1).equals(data.get("schema"))
                    || !Objects.equals(version,data.get("edition")) || !Objects.equals(inputs.get(fasta.toString()),data.get("reference_sha256"))
                    || !(data.get("samples") instanceof List<?> samples) || samples.isEmpty()
                    || !(data.get("region") instanceof String regionText))
                    throw new IOException("Workspace edition, reference or metadata differs. Use its original edition and reference.");
                if (!workspaceFiles(db).equals(data.get("files"))) throw new IOException("GenomicsDB workspace contents changed since import");
                Path vcf=dir.resolve("variants.vcf");
                command.addAll(List.of("GenotypeGVCFs","-R",fasta.toString(),"-V","gendb://"+db,"-O",vcf.toString(),
                    "--sample-ploidy",Integer.toString(integer(opts,"ploidy",2,1,64))));
                confidence(command,opts);
                legacyMq(command,opts,warnings);
                addInterval(command,dir,dictionary,region(regionText,dictionary));
                checked(command,dir,"genotype-genomicsdb",timeout,session);
                var summary=scanVcf(vcf,dictionary,false,-1);
                if (!new HashSet<>(summary.samples()).equals(new HashSet<>(samples)) || !Files.isRegularFile(Path.of(vcf+".idx")))
                    throw new IOException("Joint genotype output lacks the original sample set or variant index");
                if (!workspaceFiles(db).equals(data.get("files"))) throw new IOException("GenomicsDB workspace changed during genotyping");
                metrics.put("output_samples",summary.samples().size()); metrics.put("output_records",summary.records());
                if (summary.records()==0) warnings.add("No joint variants were emitted. Check the interval, gVCF coverage and calling threshold.");
            }
            default -> throw new IllegalArgumentException("Unknown germline operation");
        }
        var rows=new ArrayList<String[]>();
        metrics.forEach((k,v)->rows.add(new String[]{k,v.toString()}));
        table(dir.resolve("results.tsv"),List.of("metric","value"),rows);
        session.put("metrics",metrics);
    }

    private static List<Path> listedInputs(String name,Map<String,String> inputs) throws IOException {
        Path list=input(name,inputs);
        var result=new LinkedHashSet<Path>();
        try (var reader=Files.newBufferedReader(list)) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (line.isBlank()) continue;
                Path file=input(list.getParent().resolve(line.strip()).toString(),inputs).toRealPath();
                if (!result.add(file)) throw new IOException("Duplicate input: "+file);
            }
        }
        if (result.isEmpty()) throw new IOException("Input list is empty: "+list);
        return List.copyOf(result);
    }

    private static void indexVcf(Path vcf,Map<String,String> inputs) throws IOException {
        String suffix=vcf.toString().endsWith(".gz")?".tbi":".idx";
        input(vcf+suffix,inputs);
    }

    private static void addInterval(List<String> command,Path dir,SAMSequenceDictionary dictionary,Interval region) {
        var list=new IntervalList(new SAMFileHeader(dictionary)); list.add(region);
        Path path=dir.resolve("requested.interval_list"); list.write(path.toFile());
        command.addAll(List.of("-L",path.toString()));
    }

    static void legacyMq(List<String> command,Map<String,String> opts,List<String> warnings) {
        if (!bool(opts,"allow-old-rms-mq",false)) return;
        if (opts.getOrDefault("gatk-version","4.7.0.0").equals("4.0.12.0"))
            throw new IllegalArgumentException("GATK 4.0.12.0 already uses the historical RMS mapping-quality annotation.");
        command.add("--allow-old-rms-mapping-quality-annotation-data");
        warnings.add("Historical RAW_MQ processing was explicitly enabled. Differences in depth definitions can change RMS mapping quality. Prefer regenerating gVCFs with a common caller when comparing quality metrics.");
    }

    static void checked(List<String> cmd,Path dir,String log,int timeout,Map<String,Object> session) throws Exception {
        if (execute(cmd,dir,log,timeout,session)==0) return;
        try (var lines=Files.lines(dir.resolve(log+".log"))) {
            if (lines.anyMatch(s->s.contains("UnsatisfiedLinkError") || s.contains("no genomicsdb") || s.contains("Could not load native")))
                throw new DependencyUnavailable("Required native library could not load. Use a supported Linux runtime and inspect "+log+".log.");
        }
        try (var lines=Files.lines(dir.resolve(log+".log"))) {
            if (lines.anyMatch(s -> s.contains("--allow-old-rms-mapping-quality-annotation-data")))
                throw new IOException("The gVCFs contain a historical RMS mapping-quality annotation. Regenerate compatible inputs, or explicitly select --allow-old-rms-mq true after reviewing its depth and MQ limitations. See "+log+".log.");
        }
        throw new IOException("GATK "+log+" failed. Inspect "+log+".log.");
    }

    static long reportObservations(Path report) throws IOException {
        boolean arguments=false,rg=false,quality=false,covariates=false,inGroups=false;
        int eventFromEnd=-1,countFromEnd=-1; long sum=0;
        try (var reader=Files.newBufferedReader(report)) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (line.startsWith("#:GATKTable:")) {
                    inGroups=line.startsWith("#:GATKTable:RecalTable0:");
                    if (inGroups) {rg=true; eventFromEnd=-1; countFromEnd=-1;}
                    arguments|=line.startsWith("#:GATKTable:Arguments:");
                    quality|=line.startsWith("#:GATKTable:RecalTable1:");
                    covariates|=line.startsWith("#:GATKTable:RecalTable2:");
                } else if (inGroups && !line.isBlank()) {
                    var fields=Arrays.asList(line.strip().split("\\s+"));
                    if (fields.get(0).equals("ReadGroup")) {
                        int event=fields.indexOf("EventType"), count=fields.indexOf("Observations");
                        if (event<0 || count<0) throw new IOException("Invalid GATK read-group recalibration columns");
                        eventFromEnd=fields.size()-event; countFromEnd=fields.size()-count;
                    } else {
                        if (eventFromEnd<0 || fields.size()<=Math.max(countFromEnd,eventFromEnd))
                            throw new IOException("Malformed read-group recalibration row");
                        if (fields.get(fields.size()-eventFromEnd).equals("M"))
                            sum=Math.addExact(sum,Long.parseLong(fields.get(fields.size()-countFromEnd)));
                    }
                }
            }
        }
        if (!(arguments&&rg&&quality&&covariates)) throw new IOException("Missing required GATK recalibration report tables: "+report);
        return sum;
    }

    private static void compareBams(Path before,Path after,Interval interval,Map<String,Object> metrics) throws IOException {
        var factory=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT);
        long reads=0,changed=0;
        try (var source=factory.open(before);var result=factory.open(after);
             var originals=interval==null?source.iterator():source.queryOverlapping(interval.getContig(),interval.getStart(),interval.getEnd());
             var output=result.iterator()) {
            if (!result.hasIndex() || !source.getFileHeader().getSequenceDictionary().isSameDictionary(result.getFileHeader().getSequenceDictionary()))
                throw new IOException("Recalibrated BAM index or dictionary differs");
            while (originals.hasNext() && output.hasNext()) {
                var a=originals.next(); var b=output.next();
                if (!a.getReadName().equals(b.getReadName()) || a.getFlags()!=b.getFlags()
                    || !a.getReferenceIndex().equals(b.getReferenceIndex()) || a.getAlignmentStart()!=b.getAlignmentStart()
                    || !a.getCigarString().equals(b.getCigarString()) || a.getMappingQuality()!=b.getMappingQuality()
                    || !a.getMateReferenceIndex().equals(b.getMateReferenceIndex()) || a.getMateAlignmentStart()!=b.getMateAlignmentStart()
                    || a.getInferredInsertSize()!=b.getInferredInsertSize() || !Objects.equals(a.getStringAttribute("RG"),b.getStringAttribute("RG"))
                    || !Arrays.equals(a.getReadBases(),b.getReadBases())) throw new IOException("Recalibration changed read identity, alignment or bases");
                reads++; if (!Arrays.equals(a.getBaseQualities(),b.getBaseQualities())) changed++;
            }
            if (originals.hasNext() || output.hasNext()) throw new IOException("Recalibration changed the retained read count");
        }
        metrics.put("output_reads",reads); metrics.put("changed_quality_reads",changed);
    }

    private static Map<String,String> workspaceFiles(Path db) throws IOException {
        if (!Files.isDirectory(db) || Files.isSymbolicLink(db)) throw new IOException("Missing GenomicsDB workspace");
        var files=new TreeMap<String,String>();
        try (var paths=Files.walk(db)) {
            for (var path:(Iterable<Path>)paths::iterator) {
                if (Files.isSymbolicLink(path)) throw new IOException("Unexpected symbolic link in GenomicsDB workspace");
                if (Files.isRegularFile(path)) files.put(db.relativize(path).toString().replace('\\','/'),hash(path));
            }
        }
        if (files.isEmpty()) throw new IOException("Empty GenomicsDB workspace");
        return files;
    }
}
