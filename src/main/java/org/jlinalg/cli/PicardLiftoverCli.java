/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import org.yaml.snakeyaml.Yaml;
import static org.jlinalg.cli.FollowupSupport.*;

/** Variant projection using the Picard edition named by P045 and P107. */
final class PicardLiftoverCli {
    private PicardLiftoverCli() {}
    static final String VERSION = "3.1.1";
    static final String DIGEST = "15c79f51fd0ac001049f9dd7b9bac1dbdf759dcb0230a89c7f6d1f246e8bbab4";
    private static final String SETUP = "Install the official JAR with python tools/literature/install_picard.py --version 3.1.1 --allow-download where permitted, then supply --picard and a working Java 17+ runtime. Otherwise skip this analysis.";
    static final Set<String> EXTRA = Set.of("chain", "reference", "recover-swapped", "original-position", "original-alleles", "min-match", "same-contig-only", "require-rsid");

    static int run(Map<String,String> o, PrintStream output, PrintStream error) throws Exception {
        for (String k : o.keySet()) {
            if (!EXTRA.contains(k) && !Set.of("method","out","input","picard","java","timeout","memory-mb","records-in-ram","create-index").contains(k))
                throw new IllegalArgumentException("--" + k + " does not apply to liftover-vcf");
        }
        int[] exit = {0};
        externalTransaction(o, "picard-liftover-vcf", (dir, manifest) -> {
            Map<String,Object> session = new LinkedHashMap<>();
            List<String> warnings = new ArrayList<>();
            String status = "completed";
            try {
                int timeout = integer(o,"timeout",3600,1,86400);
                int memory = integer(o,"memory-mb",2048,128,65536);
                int records = integer(o,"records-in-ram",100000,1000,1000000);
                boolean index = bool(o,"create-index",true);
                boolean sameContig=bool(o,"same-contig-only",false), requireRsid=bool(o,"require-rsid",false);
                boolean originalPosition=bool(o,"original-position",sameContig);
                if (sameContig && !originalPosition) throw new IOException("--same-contig-only requires --original-position true to compare contig names.");
                double minMatch = number(o,"min-match",1.0);
                if (minMatch <= 0 || minMatch > 1) throw new IOException("--min-match must be in (0,1]");
                Path vcf = file(required(o,"input")), chain = file(required(o,"chain"));
                Path reference = file(required(o,"reference")), dictionary = file(AlignmentToolsCli.dictionary(reference).toString());
                Path fai = Path.of(reference + ".fai");
                List<Path> inputs = new ArrayList<>(List.of(vcf,chain,reference,dictionary));
                if (Files.exists(fai)) inputs.add(file(fai.toString()));
                var hashes = new LinkedHashMap<String,String>();
                for (Path p : inputs) hashes.put(p.toString(),hash(p));
                session.put("input_sha256",hashes);
                Path jar = Path.of(required(o,"picard")).toAbsolutePath().normalize();
                if (!Files.isRegularFile(jar) || !hash(jar).equals(DIGEST)) throw new Missing("Supply the official Picard " + VERSION + " JAR. Its SHA-256 must be " + DIGEST);
                session.put("picard_jar_sha256",DIGEST);
                String defaultJava=Path.of(System.getProperty("java.home"),"bin",java.io.File.separatorChar=='\\'?"java.exe":"java").toString();
                var jvm = new ArrayList<>(List.of(executable(o.getOrDefault("java",defaultJava)),
                    "-Xmx"+memory+"m","-jar",jar.toString(),"LiftoverVcf"));
                // Picard's informational version path may return 1.
                var version = new ArrayList<>(jvm); version.add("--version");
                try {
                    int rc = AlignmentToolsCli.execute(version,dir,"version.log",60,session);
                    if ((rc != 0 && rc != 1) || !Files.readString(dir.resolve("version.log")).strip().equals("Version:"+VERSION))
                        throw new IOException("Version probe failed. Inspect version.log.");
                } catch (IOException e) { throw new Missing(e.getMessage()); }
                session.put("picard_version",VERSION);
                Path lifted=dir.resolve("lifted.vcf"), rejected=dir.resolve("rejected.vcf");
                Count in = inspect(vcf,null,false,false);
                Path tmp=Files.createDirectory(dir.resolve("tmp"));
                var command = new ArrayList<>(jvm);
                boolean recover=bool(o,"recover-swapped",false);
                command.addAll(List.of("I="+vcf,"CHAIN="+chain,"R="+reference,"O="+lifted,"REJECT="+rejected,
                    "RECOVER_SWAPPED_REF_ALT="+recover,"WRITE_ORIGINAL_POSITION="+originalPosition,
                    "WRITE_ORIGINAL_ALLELES="+bool(o,"original-alleles",false),"LIFTOVER_MIN_MATCH="+minMatch,
                    "CREATE_INDEX="+index,"MAX_RECORDS_IN_RAM="+records,"TMP_DIR="+tmp));
                int rc = AlignmentToolsCli.execute(command,dir,"external.log",timeout,session);
                if (rc != 0) throw new IOException("Picard returned "+rc+". Inspect external.log and check the chain direction and target contigs.");
                Count out=inspect(lifted,in.samples(),true,false), reject=inspect(rejected,in.samples(),false,true);
                if (out.records()+reject.records()!=in.records()) throw new IOException("Accepted and rejected variants do not account for every input record.");
                if (index && !Files.isRegularFile(Path.of(lifted+".idx"))) throw new IOException("Picard omitted the requested target VCF index.");
                // This Picard release indexes every sorted VCF even with CREATE_INDEX=false.
                if (!index) Files.deleteIfExists(Path.of(lifted+".idx"));
                for (Path p : inputs) if (!hashes.get(p.toString()).equals(hash(p))) throw new IOException("Input changed during liftover: "+p);
                if (!hash(jar).equals(DIGEST)) throw new IOException("The Picard JAR changed during execution.");
                session.put("input_records",in.records()); session.put("accepted_records",out.records());
                session.put("rejected_records",reject.records()); session.put("reject_filter_counts",reject.filters());
                if (sameContig || requireRsid) {
                    var counts=filterStudy(lifted,dir,sameContig,requireRsid);
                    if (counts.get("kept")+counts.get("excluded")!=out.records()) throw new IOException("Study-filter partition differs from target VCF.");
                    session.put("study_filter_counts",counts);
                    if (counts.get("excluded")>0) warnings.add("Study filters excluded "+counts.get("excluded")+" lifted variants. Inspect study-excluded.vcf and session.yaml. study.vcf contains the retained variants.");
                }
                if (reject.records()>0) warnings.add(reject.records()+" of "+in.records()+" variants were rejected. Inspect rejected.vcf in the input coordinate system. Check chain direction, reference allele and filter reason before downstream use.");
                if (recover) warnings.add("For records flagged SwappedAlleles, verify the effect allele, effect size and allele-specific annotations before GWAS analysis. Picard updates selected fields. Other annotations can still refer to the original allele.");
                try (var lines=Files.lines(dir.resolve("external.log"))) {
                    var messages=lines.filter(line->line.matches(".*\\bWARN(?:ING)?\\b.*")).limit(100).toList();
                    if (!messages.isEmpty()) { session.put("upstream_warnings_first_100",messages); warnings.add("Read the original Picard warnings in external.log before using lifted.vcf."); }
                }
                table(dir.resolve("results.tsv"),List.of("input_records","accepted_records","rejected_records"),
                    List.<String[]>of(new String[]{Long.toString(in.records()),Long.toString(out.records()),Long.toString(reject.records())}));
                if (!warnings.isEmpty()) status="completed-with-warnings";
            } catch (Exception e) {
                exit[0]=e instanceof Missing ? 3 : 2;
                status=exit[0]==3 ? "skipped-dependency-unavailable" : "failed";
                for (String n : List.of("lifted.vcf","lifted.vcf.idx","rejected.vcf","rejected.vcf.idx","study.vcf","study-excluded.vcf","results.tsv")) {
                    Path p=dir.resolve(n);
                    if (Files.exists(p)) Files.move(p,Files.createDirectories(dir.resolve("partial")).resolve(n));
                }
                warnings.add(e.getMessage()+"\n\n"+(exit[0]==3 ? SETUP : "Check the VCF, source-to-target chain, target FASTA and matching dictionary. Correct the cause and rerun to a new directory."));
            }
            if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# "+(exit[0]==3 ? "ANALYSIS SKIPPED" : exit[0]==2 ? "ANALYSIS FAILED" : "LIFTOVER WARNINGS")+"\n\n"+String.join("\n\n",warnings)+"\n");
            manifest.put("analysis_status",status);
            Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+status+"\"}\n");
            Files.writeString(dir.resolve("session.yaml"),new Yaml().dump(session));
        });
        Path destination=Path.of(o.get("out"));
        if (Files.exists(destination.resolve("WARNINGS.md"))) error.println("LIFTOVER STATUS: read "+destination.resolve("WARNINGS.md")+" for required actions.");
        if (exit[0]==0) output.println("Variant liftover completed: "+destination);
        return exit[0];
    }

    private static Path file(String name) throws IOException {
        Path p=Path.of(name).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new IOException("Missing input file: "+p);
        return p;
    }
    private record Count(long records,List<String> samples,Map<String,Long> filters) {}
    private static Map<String,Long> filterStudy(Path lifted,Path dir,boolean sameContig,boolean requireRsid) throws IOException {
        long kept=0,excluded=0,changed=0,withoutRsid=0;
        try (var in=Files.newBufferedReader(lifted); var pass=Files.newBufferedWriter(dir.resolve("study.vcf"));
             var fail=Files.newBufferedWriter(dir.resolve("study-excluded.vcf"))) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.startsWith("#")) {
                    pass.write(line); pass.newLine(); fail.write(line); fail.newLine(); continue;
                }
                String[] columns=line.split("\\t",9);
                boolean different=false;
                if (sameContig) {
                    String source=null;
                    for (String field : columns[7].split(";")) if (field.startsWith("OriginalContig=")) source=field.substring("OriginalContig=".length());
                    if (source==null || source.isBlank()) throw new IOException("Missing Picard OriginalContig for "+columns[0]+":"+columns[1]);
                    different=!source.equals(columns[0]);
                }
                boolean missing=requireRsid && java.util.Arrays.stream(columns[2].split(";")).noneMatch(s->s.matches("rs[0-9]+"));
                if (different) changed++;
                if (missing) withoutRsid++;
                var writer=pass;
                if (different || missing) { writer=fail; excluded++; } else kept++;
                writer.write(line); writer.newLine();
            }
        }
        return Map.of("kept",kept,"excluded",excluded,"changed_contig",changed,"missing_rsid",withoutRsid);
    }
    private static Count inspect(Path vcf,List<String> expected,boolean sorted,boolean rejected) throws IOException {
        try (var reader=new VCFFileReader(vcf,false); var variants=reader.iterator()) {
            var header=reader.getFileHeader();
            var samples=List.copyOf(header.getGenotypeSamples());
            if (expected!=null && !expected.equals(samples)) throw new IOException("Sample names or order changed in "+vcf);
            SAMSequenceDictionary dict=header.getSequenceDictionary();
            long total=0;
            int lastContig=-1,lastPosition=0;
            var filters=new TreeMap<String,Long>();
            while (variants.hasNext()) {
                var variant=variants.next();
                if (sorted) {
                    int contig=dict.getSequenceIndex(variant.getContig());
                    if (contig<0 || contig<lastContig || contig==lastContig && variant.getStart()<lastPosition)
                        throw new IOException("Target VCF has an unknown contig or is out of order.");
                    lastContig=contig; lastPosition=variant.getStart();
                }
                if (rejected && !variant.isFiltered()) throw new IOException("Rejected variant lacks a filter reason.");
                if (rejected) for (String f : variant.getFilters()) filters.merge(f,1L,Long::sum);
                total++;
            }
            return new Count(total,samples,filters);
        }
    }
    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) { super(message); }
    }
}
