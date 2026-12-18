/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

/** Execute both P020 paired-end Snakemake workflows from the verified 0.1.2 source. */
final class ChipZwartRun {
    private ChipZwartRun() {}
    static final String RELEASE="381b294ae510425e4b540062f10d84c3f80a28e7";
    private static final String ORIGINAL="/shared/data/Zwartlab/snakepipes_indices/hg38/";
    private static final String BAMS="_mapq20_mdup_sorted";
    private static final String REPORT="all_samples_FRiP_report.tsv";
    private static final Map<String,String> PINS=Map.of(
        "workflow/DNAmapping.snakefile","d4e1a05b50e3213ca2b75b4f069451a0f3b6091fe295fb68384f37547e10642f",
        "workflow/peakcalling.snakefile","77baa4b804ccd30ec30916feac3e77511e5163bf6af0b349afcf36d47c62a72f",
        "config/configfile_DNAmapping.yaml","cb7de9a1354d968c7b05b6ce3c0e76360e2fddbe993bef5eaa245445d2772b7e",
        "config/configfile_peakCalling.yaml","8a24e12335d41f31ceb69616041b19aaa8fbf39aa0000d8c6398a6c8b95ecc66",
        "linux-64.lock","dc4ad00550ed822a0feb60c3dbbbb63d924e3d8256b038658643e7ca5e490448");

    private static void check(boolean ok,String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    static Path runtime(Path home) throws IOException {
        Path root=home.resolve("chip-zwart");
        for (var pin:PINS.entrySet()) {
            Path f=root.resolve(pin.getKey());
            if (!Files.isReadable(f)) throw new NoSuchFileException("Install ChIP_Zwart 0.1.2. Missing "+f);
            check(hash(f).equals(pin.getValue()),"Runtime checksum mismatch at "+f);
        }
        // The workflow interpolates paths directly in bash. Only fixed aliases reach it.
        check(home.toString().matches("/[A-Za-z0-9_./-]+"),"Use a Linux runtime path without whitespace or shell metacharacters");
        for (String app:List.of("snakemake","cutadapt","samtools","bwa","gatk","macs2","bamCoverage",
                "multiBigwigSummary","plotCorrelation","plotPCA","multiqc","fastqc","bedtools","java"))
            if (!Files.isExecutable(home.resolve("bin").resolve(app)))
                throw new NoSuchFileException("Install the complete pinned runtime. Missing executable "+app);
        for (String app:List.of("bash","bc","awk","mawk","grep","sed","cut","sort","realpath","wc","cat","ln","ls")) {
            if (List.of(home.resolve("bin"),Path.of("/usr/bin"),Path.of("/bin")).stream()
                    .noneMatch(d -> Files.isExecutable(d.resolve(app)) && Files.isRegularFile(d.resolve(app))))
                throw new NoSuchFileException("Install "+app+" in the workflow PATH or skip this analysis");
        }
        Set<String> packages=new HashSet<>();
        for (String line:Files.readAllLines(root.resolve("linux-64.lock")))
            if (line.contains("#")) packages.add(line.substring(line.indexOf('#')+1));
        try (var metadata=Files.newDirectoryStream(home.resolve("conda-meta"),"*.json")) {
            for (Path record:metadata) {
                var obj=ScviRecipeJson.parse(Files.readString(record));
                check(obj instanceof Map<?,?> m && packages.remove(m.get("sha256")),
                        "Installed package differs from the Linux lock. Check "+record.getFileName());
            }
        }
        check(packages.isEmpty(),"Incomplete runtime. Reinstall in a new directory.");
        return root;
    }

    private static Path output(Path dir,String name) throws IOException {
        Path file=dir.resolve(name);
        check(Files.isRegularFile(file) && Files.size(file)>0,"Expected nonempty workflow output "+name);
        return file;
    }

    private static void templates(Path root,Path dir,boolean map,boolean umi) throws IOException {
        String name=map?"DNAmapping":"peakcalling";
        String cfg=map?"configfile_DNAmapping.yaml":"configfile_peakCalling.yaml";
        String rules=Files.readString(root.resolve("workflow/"+name+".snakefile"))
                .replace(ORIGINAL+"BWAIndex/genome.fa",dir+"/genome.fa")
                .replace(ORIGINAL+"annotation/blacklist.bed",dir+"/mask.bed");
        check(!rules.contains(ORIGINAL) && rules.contains(dir+"/genome.fa"),"Missing source reference path");
        Files.writeString(dir.resolve(name+".snakefile"),rules);
        String config=Files.readString(root.resolve("config/"+cfg));
        config=config.replaceFirst("(?m)^genome:.*$","genome: hg38")
                .replaceFirst("(?m)^paired_end:.*$","paired_end: True")
                .replaceFirst("(?m)^umi_present:.*$","umi_present: "+(umi?"True":"False"))
                .replaceFirst("(?m)^output_directory:.*$","output_directory: "+dir+"/"+name);
        if (map) config=config.replaceFirst("(?m)^fastq_directory:.*$","fastq_directory: "+dir+"/reads");
        else config=config.replaceFirst("(?m)^runs_directory:.*$","runs_directory: "+dir+"/DNAmapping/02_BAM")
                .replaceFirst("(?m)^sample_config_table:.*$","sample_config_table: "+dir+"/pairs.tsv")
                .replaceFirst("(?m)^bam_suffix:.*$","bam_suffix: "+BAMS+".bam")
                .replaceFirst("(?m)^skip_bam_filtering:.*$","skip_bam_filtering: True");
        Files.writeString(dir.resolve(name+".yaml"),config);
    }

    private static void invoke(Path home,Path dir,String name,Path log,long deadline,String... targets)
            throws IOException,InterruptedException {
        var command=new ArrayList<>(List.of(home.resolve("bin/snakemake").toString(),"--cores","1","--snakefile",
                dir.resolve(name+".snakefile").toString(),"--configfile",dir.resolve(name+".yaml").toString(),
                "--latency-wait","30","--printshellcmds"));
        Collections.addAll(command,targets);
        var pb=new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true)
                .redirectOutput(ProcessBuilder.Redirect.appendTo(log.toFile()));
        var env=pb.environment();
        env.remove("PYTHONPATH");
        env.remove("PYTHONHOME");
        env.remove("SNAKEMAKE_PROFILE");
        env.remove("CLASSPATH");
        env.put("CONDA_PREFIX",home.toString());
        env.put("JAVA_HOME",home.toString());
        env.put("PATH",home.resolve("bin")+":/usr/bin:/bin");
        env.put("HOME",dir.resolve("home").toString());
        env.put("TMPDIR",dir.resolve("tmp").toString());
        env.put("MPLCONFIGDIR",dir.resolve("tmp/mpl").toString());
        env.put("JAVA_TOOL_OPTIONS","-XX:ActiveProcessorCount=1 -Djava.io.tmpdir="+dir.resolve("tmp"));
        env.put("PYTHONHASHSEED","0");
        env.put("LC_ALL","C.UTF-8");
        for (String k:List.of("PYTHONNOUSERSITE","PYTHONDONTWRITEBYTECODE","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS","OMP_NUM_THREADS")) env.put(k,"1");
        Process run;
        try { run=pb.start(); }
        catch (IOException ex) { throw new AccessDeniedException("Cannot launch Snakemake. Check runtime and permissions. "+ex.getMessage()); }
        try {
            run.getOutputStream().close();
            check(run.waitFor(Math.max(0,deadline-System.nanoTime()),TimeUnit.NANOSECONDS),
                    "Timed out in "+name+". Inspect chip-zwart.log and increase --timeout-seconds");
            check(run.exitValue()==0,name+" exited "+run.exitValue()+". Check chip-zwart.log for the failing rule");
        } finally {
            if (run.isAlive()) {
                var children=run.descendants().toList();
                run.destroyForcibly();
                children.forEach(ProcessHandle::destroyForcibly);
                run.waitFor();
            }
        }
    }

    // Capture the most recent nonempty rule diagnostics before discarding partial outputs.
    static void diagnostics(Path dir,Path log) {
        try (var files=Files.walk(dir);
             var out=Files.newOutputStream(log,StandardOpenOption.APPEND)) {
            var recent=files.filter(p -> Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS))
                    .filter(p -> Set.of("logs","MarkDuplicates_logs").contains(p.getParent().getFileName().toString()))
                    .filter(p -> p.getFileName().toString().matches(".+\\.(err|out|log)") && p.toFile().length()>0)
                    .sorted(Comparator.comparingLong((Path p) -> p.toFile().lastModified()).reversed())
                    .limit(8).toList();
            for (Path path:recent) {
                out.write(("\n--- End of "+dir.relativize(path)+" ---\n")
                        .getBytes(java.nio.charset.StandardCharsets.UTF_8));
                try (var data=new RandomAccessFile(path.toFile(),"r")) {
                    byte[] tail=new byte[(int)Math.min(8192L,data.length())];
                    data.seek(data.length()-tail.length);
                    data.readFully(tail);
                    out.write(tail);
                }
            }
        } catch (IOException | UncheckedIOException ignored) {
            // Keep the original failure even if a rule removed its diagnostic files.
        }
    }

    private static void audit(Path dir,ChipZwartSamples.Prepared data,Path stage,boolean withUmi,Map<String,Long> totals,
                              List<String> warnings) throws IOException {
        Path dna=dir.resolve("DNAmapping");
        Path peaks=dir.resolve("peakcalling");
        String qc="05_Quality_controls_and_statistics/";
        output(dna,"03_quality_controls/multiQC_bam_filtered/multiQC_bam_filtered.html");
        output(peaks,qc+"multiQC/multiQC_report.html");
        for (String sample:data.samples()) {
            String id=sample+BAMS;
            output(dna,"02_BAM/"+id+".bam");
            output(dna,"02_BAM/"+id+".bai");
            output(dna,"02_BAM/MarkDuplicates_metrics/"+sample+"_MarkDuplicates_metrics.txt");
            if (withUmi) output(dna,"02_BAM/umi_metrics/"+sample+"_UMI_metrics.txt");
            output(peaks,"02_fastQC_on_BAM_filtered/"+id+"_fastqc.zip");
            output(peaks,"03_bigWig_bamCoverage/RPGC_normalized/"+sample+"_mapq20_mdup_RPGC.normalized_bs50.bw");
            output(peaks,"03_bigWig_bamCoverage/raw_coverage/"+sample+"_mapq20_mdup_raw.coverage_bs50.bw");
        }
        var source=Files.readAllLines(output(peaks,qc+"peaks_stats/"+REPORT));
        check(source.size()==data.pairs().size()+1,"FRiP row count");
        var nativeDir=Files.createDirectory(stage.resolve("native-qc"));
        int i=0;
        for (var pair:data.pairs()) {
            String id=pair.target();
            String base="04_Called_peaks/"+id+".filtered.BAMPE_peaks";
            String ext=pair.mode()+"Peak";
            var folder=Files.createDirectory(nativeDir.resolve(id));
            Path raw=output(peaks,base+"."+ext);
            var metrics=ChipZwartQc.run(dna.resolve("02_BAM/"+id+BAMS+".bam"),raw,dir.resolve("mask.bed"),
                    id,pair.mode(),folder,warnings);
            var calculated=Files.readAllLines(folder.resolve(REPORT));
            check(source.get(0).equals(calculated.get(0)) && source.get(++i).equals(calculated.get(1)),
                    "Java and original raw-peak QC disagree for "+id);
            Path cleaned=peaks.resolve(base+"_chr."+ext);
            check(Files.isRegularFile(cleaned) && Files.mismatch(cleaned,folder.resolve("peaks_chr."+ext))==-1,
                    "Java and original blacklist subtraction disagree for "+id);
            for (String field:List.of("mapped_reads","reads_in_peaks","n_peaks","retained_segments"))
                totals.merge(field,metrics.get(field),Math::addExact);
        }
        Files.copy(peaks.resolve(qc+"peaks_stats/"+REPORT),stage.resolve(REPORT));
        totals.put("verified_targets",(long)i);
        totals.put("bigwigs",2L*data.samples().size());

        // The second workflow links to BAMs from the first one using absolute staging paths.
        // Retain one physical copy, with no links back to the temporary working directory.
        removeTree(peaks.resolve("01_BAM_filtered"));
        removeTree(dna.resolve("01_trimmed_fastq"));
        for (String name:List.of("DNAmapping","peakcalling")) {
            var results=dir.resolve(name);
            removeTree(results.resolve(".snakemake"));
            try (var paths=Files.walk(results)) {
                check(paths.noneMatch(Files::isSymbolicLink),"Unexpected symlink in "+name);
            }
            Files.move(results,stage.resolve(name));
        }
    }

    static Map<String,String> reference(Path fasta,Path mask,Path dir) throws IOException {
        Map<String,String> indexes=new TreeMap<>();
        Files.createSymbolicLink(dir.resolve("genome.fa"),fasta.toRealPath());
        for (String suffix:List.of(".fai",".amb",".ann",".bwt",".pac",".sa")) {
            Path f=Path.of(fasta+suffix);
            if (!Files.isRegularFile(f) || !Files.isReadable(f))
                throw new NoSuchFileException("Run bwa index and samtools faidx on GRCh38. Missing "+f);
            check(Files.size(f)>0,"Empty index "+f);
            indexes.put(suffix,hash(f));
            Files.createSymbolicLink(dir.resolve("genome.fa"+suffix),f.toRealPath());
        }
        var coords=new HashMap<String,Long>();
        List<String> fai=Files.readAllLines(Path.of(fasta+".fai"));
        try (var ann=Files.newBufferedReader(Path.of(fasta+".ann"))) {
            String[] header=ann.readLine().trim().split("\\s+");
            check(header.length==3 && Integer.parseInt(header[1])==fai.size(),"BWA and samtools sequence count mismatch");
            long total=0;
            for (String row:fai) {
                String[] seq=row.split("\t");
                String id=ann.readLine(), len=ann.readLine();
                check(seq.length>=2 && id!=null && len!=null,"Malformed FASTA index");
                String[] a=id.trim().split("\\s+"), b=len.trim().split("\\s+");
                long n=Long.parseLong(seq[1]);
                check(a.length>=2 && b.length>=2 && a[1].equals(seq[0]) && n>0 &&
                      Long.parseLong(b[0])==total && Long.parseLong(b[1])==n && coords.put(seq[0],n)==null,
                      "Reference index mismatch on "+seq[0]);
                total=Math.addExact(total,n);
            }
            check(ann.readLine()==null && total==Long.parseLong(header[0]),"BWA annotation length mismatch");
        }
        check(Long.valueOf(248956422L).equals(coords.get("1")) && Long.valueOf(50818468L).equals(coords.get("22")),
                "Supply GRCh38 with unprefixed chromosomes 1 and 22 (hg38 workflow profile)");
        int n=0;
        try (var reader=Files.newBufferedReader(mask)) {
            for (String line;(line=reader.readLine())!=null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] fields=line.split("\t");
                check(fields.length>=3 && coords.containsKey(fields[0]),"Use tab-delimited blacklist coordinates and exact reference contigs");
                long start=Long.parseLong(fields[1]),end=Long.parseLong(fields[2]);
                check(start>=0 && start<end && end<=coords.get(fields[0]),"Invalid blacklist interval on "+fields[0]);
                n++;
            }
        }
        check(n>0,"Supply a nonempty blacklist BED");
        Files.createSymbolicLink(dir.resolve("mask.bed"),mask.toRealPath());
        return indexes;
    }

    static Map<String,Long> run(Map<String,String> options,Map<String,Path> files,Path stage,List<String> warnings,
                                Map<String,Object> manifest) throws IOException,InterruptedException {
        String umi=options.get("umi");
        check(Set.of("ena","absent","present").contains(umi),"Specify --umi absent, present or ena");
        int seconds=integer(options,"timeout-seconds",86400,1,604800);
        Path home=Path.of(options.get("runtime")).toAbsolutePath().normalize();
        Path root=runtime(home);
        manifest.put("workflow_commit",RELEASE);
        manifest.put("source_sha256",PINS);
        manifest.put("snakemake_cores",1);
        warnings.add("Use the released paired hg38 profile. It uses BWA 0.7.17, GATK 4.3.0.0 mate-aware marking, "
                +"MACS2 2.2.7.1 q=0.01 and deepTools 3.5.1. P020 lists different software versions.");
        warnings.add("Verify the declared UMI mode ("+umi+") and id-map.tsv. Inspect the raw calls and pre-subtraction FRiP. "
                +"Filtered peak metadata can refer to the original intervals. Differential analysis and annotation are separate.");
        Path dir=Files.createDirectory(stage.resolve("job")).toAbsolutePath();
        check(dir.toString().matches("/[A-Za-z0-9_./-]+") && !dir.toString().contains("gz"),
                "Use a simple Linux output parent without whitespace, shell metacharacters or a gz substring");
        Files.createDirectory(dir.resolve("tmp"));
        Files.createDirectory(dir.resolve("home"));
        Map<String,String> indexes=reference(files.get("genome"),files.get("blacklist"),dir);
        manifest.put("index_sha256",indexes);
        var prepared=ChipZwartSamples.prepare(files.get("samples"),umi,dir,warnings);
        var totals=new LinkedHashMap<String,Long>();
        totals.put("samples",(long)prepared.samples().size());
        totals.put("read_pairs",prepared.readPairs());
        totals.put("targets",(long)prepared.pairs().size());
        for (boolean map:List.of(true,false)) templates(root,dir,map,!umi.equals("absent"));
        long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(seconds);
        Path log=stage.resolve("chip-zwart.log");
        invoke(home,dir,"DNAmapping",log,deadline);
        if (prepared.pairs().size()>1) {
            // The merge rule globs *Peak. Run it before QC writes *_chr.*Peak
            // so comparisons never combine raw calls with their masked copies.
            invoke(home,dir,"peakcalling",log,deadline,"merge_all_peaks_PE");
            warnings.add("Merged raw calls before blacklist subtraction for multi-target comparisons.");
        }
        invoke(home,dir,"peakcalling",log,deadline);
        audit(dir,prepared,stage,!umi.equals("absent"),totals,warnings);
        for (var file:indexes.entrySet())
            check(hash(dir.resolve("genome.fa"+file.getKey())).equals(file.getValue()),
                    "Reference index changed during workflow "+file.getKey());
        for (String file:List.of("id-map.tsv","pairs.tsv","DNAmapping.yaml","peakcalling.yaml"))
            Files.move(dir.resolve(file),stage.resolve(file));
        removeTree(dir);
        return totals;
    }
}
