/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class VireoCli {
    private VireoCli() {}
    private static final String VERSION = "0.5.8";
    private static final String INSTALL = "Install vireoSNP==0.5.8 with its dependencies and gzip, then select its interpreter with --python. See docs/vireo.md.";
    private static final String HELP = """
        vireo --method assign --cells CELLS.vcf.gz|CELLSNP_DIR --out NEW [--python PYTHON]
          [--donors DONORS.vcf.gz --geno-tag PL|GT|GP] [--n-donors N] [--learn-genotypes true|false]
          [--seed N] [--initializations N] [--threads N]
        vireo --method singlets --input donor_ids.tsv[.gz] --out NEW
        Assign uses Vireo 0.5.8. Provide donor genotypes, a donor count, or both for partial reference.
        Exit 3 skips the analysis if its runtime is unavailable. Inspect WARNINGS.md for required actions.
        """;
    private static final Set<String> OPTIONS = Set.of("method","out","cells","donors","input","python","geno-tag","n-donors","learn-genotypes","threads","seed","initializations");
    private static final Pattern DIMENSIONS = Pattern.compile("^\\[vireo] Demultiplex (\\d+) cells to (\\d+) donors with (\\d+) variants\\.");
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            Map<String,String> o = options(args,OPTIONS);
            String method = required(o,"method");
            if (!Set.of("singlets","assign").contains(method)) throw new IOException("Choose assign or singlets");
            int[] status = {0};
            externalTransaction(o,"vireo-"+method,(dir,manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    List<String> warnings = new ArrayList<>();
                    VireoAssignments.Counts counts;
                    if (method.equals("singlets")) {
                        if (!Set.of("method","out","input").containsAll(o.keySet())) throw new IOException("singlets accepts only --input and --out");
                        Path input=Path.of(required(o,"input")).toRealPath();
                        String before=hash(input);
                        counts=VireoAssignments.extract(input,work.resolve("singlets.tsv"),null);
                        RegenieRuntime.verify(Map.of(input,before));
                    } else {
                        if (o.containsKey("input")) throw new IOException("Use --cells for assign");
                        counts=assign(o,dir,work,manifest,warnings);
                    }
                    manifest.put("cells",counts.cells()); manifest.put("singlets",counts.singlets());
                    manifest.put("doublets",counts.doublets()); manifest.put("unassigned",counts.unassigned());
                    manifest.put("assignment_counts",counts.byLabel());
                    if (counts.singlets()==0) warnings.add("No cells were called singlets. Check variant coverage, the donor reference and pool composition.");
                    if (!warnings.isEmpty()) {
                        Files.write(dir.resolve("WARNINGS.md"),warnings);
                        err.println("VIREO WARNING. "+String.join(" ",warnings));
                    }
                    manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warnings");
                    Files.move(work,dir.resolve("results"));
                } catch (Exception ex) {
                    try (var files=Files.walk(work)) {
                        for (Path path:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(path);
                    }
                    boolean skipped=ex instanceof Unavailable;
                    status[0]=skipped?3:2;
                    manifest.put("analysis_status",skipped?"skipped-dependency-unavailable":"failed");
                    String msg=(skipped?"SKIPPED ANALYSIS. ":"VIREO FAILED. ")+ex.getMessage()+" Check the stage logs and retry in a new output directory.";
                    Files.writeString(dir.resolve("WARNINGS.md"),msg+"\n"); err.println(msg);
                }
            });
            return status[0];
        } catch (Exception ex) { err.println("VIREO FAILED. "+ex.getMessage()); return 2; }
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) { super(message); }
    }

    private static VireoAssignments.Counts assign(Map<String,String> o,Path dir,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String python=executable(o.getOrDefault("python","python3"));
        String probe="import importlib.metadata as m,shutil; from vireoSNP.vireo import main; print(m.version('vireoSNP')); raise SystemExit(0 if shutil.which('gzip') else 3)";
        Path probeLog=dir.resolve("runtime.log");
        int probeStatus;
        try { probeStatus=runProcess(List.of(python,"-c",probe),dir,probeLog); }
        catch (IOException ex) { throw new Unavailable(INSTALL+" "+ex.getMessage()); }
        if (probeStatus!=0 || !Files.readAllLines(probeLog).contains(VERSION)) throw new Unavailable(INSTALL);
        manifest.put("vireo_version",VERSION);
        Path cells=Path.of(required(o,"cells")).toRealPath();
        Map<Path,String> hashes=new LinkedHashMap<>();
        List<String> barcodes;
        if (Files.isDirectory(cells)) {
            for (String name:List.of("cellSNP.base.vcf.gz","cellSNP.samples.tsv","cellSNP.tag.AD.mtx","cellSNP.tag.DP.mtx")) {
                Path file=cells.resolve(name);
                hashes.put(file,hash(file));
            }
            barcodes=VireoAssignments.samples(cells.resolve("cellSNP.samples.tsv"),false);
        } else {
            hashes.put(cells,hash(cells)); barcodes=VireoAssignments.samples(cells,true);
        }
        int seed=integer(o,"seed",19,0,Integer.MAX_VALUE);
        int threads=integer(o,"threads",1,1,Integer.MAX_VALUE);
        int initializations=integer(o,"initializations",50,1,Integer.MAX_VALUE);
        List<String> cmd=new ArrayList<>(List.of(python,"-m","vireoSNP.vireo","-c",cells.toString(),"-o","work",
            "--randSeed",String.valueOf(seed),"--nproc",String.valueOf(threads),"--nInit",String.valueOf(initializations),"--noPlot"));
        List<String> reference=List.of();
        if (o.containsKey("donors")) {
            Path donors=Path.of(required(o,"donors")).toRealPath();
            hashes.put(donors,hash(donors)); reference=VireoAssignments.samples(donors,true);
            for(String name:reference) if(name.contains(",") || name.codePointCount(0,name.length())>100 || Set.of("doublet","unassigned").contains(name))
                throw new IOException("Donor names must be unambiguous in the upstream call and pair columns: "+name);
            String tag=o.getOrDefault("geno-tag","PL");
            if (!Set.of("PL","GT","GP").contains(tag)) throw new IOException("Choose PL, GT or GP for donor genotypes");
            cmd.addAll(List.of("-d",donors.toString(),"-t",tag));
            if (bool(o,"learn-genotypes",false)) cmd.add("--forceLearnGT");
        } else if (!o.containsKey("n-donors") || o.containsKey("geno-tag") || o.containsKey("learn-genotypes")) {
            throw new IOException("Provide --n-donors for reference-free assignment. --geno-tag and --learn-genotypes require --donors.");
        }
        int n=integer(o,"n-donors",reference.size(),2,Integer.MAX_VALUE);
        cmd.addAll(List.of("-N",Integer.toString(n)));
        manifest.put("donor_count",n); manifest.put("seed",seed);
        var hashRecord=new TreeMap<String,String>(); hashes.forEach((p,h)->hashRecord.put(p.toString(),h));
        manifest.put("input_sha256",hashRecord);
        Path log=dir.resolve("vireo.log");
        if (runProcess(cmd,dir,log)!=0) throw new IOException("Original Vireo failed. Inspect vireo.log, genotype tags, allele counts and sample names.");
        int variants=-1;
        Pattern overlap=Pattern.compile("^\\[vireo] (\\d+) out (\\d+) variants matched to donor VCF");
        try (var reader=Files.newBufferedReader(log)) {
            String line;
            while ((line=reader.readLine())!=null) {
                Matcher m=DIMENSIONS.matcher(line);
                if (m.find()) {
                    if (Integer.parseInt(m.group(1))!=barcodes.size() || Integer.parseInt(m.group(2))!=n)
                        throw new IOException("Vireo reported unexpected cell or donor counts");
                    variants=Integer.parseInt(m.group(3));
                }
                Matcher matched=overlap.matcher(line);
                if (matched.find()) {
                    int shared=Integer.parseInt(matched.group(1)), total=Integer.parseInt(matched.group(2));
                    manifest.put("matched_variants",shared); manifest.put("candidate_variants",total);
                    if (shared<total) warnings.add("Vireo matched "+shared+" of "+total+" cell variants to the donor VCF. Check assembly and alleles if the overlap is unexpected.");
                }
                if (line.toLowerCase(Locale.ROOT).contains("warning")) warnings.add(line);
            }
        }
        if (variants<=0) throw new IOException("No usable variants reported. Check variant build, alleles and coverage.");
        manifest.put("variants_used",variants);
        var donorNames=VireoAssignments.probabilities(work.resolve("prob_singlet.tsv.gz"),barcodes);
        if (donorNames.size()!=n || (reference.size()==n && !donorNames.equals(reference)))
            throw new IOException("Unexpected donor names or donor count in the posterior output");
        if (reference.size()<n || bool(o,"learn-genotypes",false)) {
            Path learned=work.resolve("GT_donors.vireo.vcf.gz");
            if (!VireoAssignments.samples(learned,true).equals(donorNames))
                throw new IOException("Inferred genotype VCF donors differ from the assignment posteriors");
            try (var in=IbdSegments.reader(learned)) {
                int records=0;
                for(String line; (line=in.readLine())!=null;) {
                    if (line.startsWith("#")) continue;
                    String[] row=line.split("\t",-1);
                    if(row.length!=9+n || !row[8].equals("GT:AD:DP:PL"))
                        throw new IOException("Incomplete inferred genotype row in "+learned.getFileName());
                    records++;
                }
                if (records!=variants) throw new IOException("Inferred genotype VCF and model variant counts differ");
            }
        }
        var pairs=VireoDoublets.annotate(work,donorNames,barcodes);
        manifest.put("unordered_model_pairs",pairs.pairs());
        manifest.put("cells_with_different_best_pair_label",pairs.differingBestLabels());
        manifest.put("called_doublets_with_different_pair_label",pairs.differingDoubletCalls());
        warnings.add("Vireo 0.5.8 writes ordered pair labels for unordered doublet probabilities. Use model-pair-probabilities.tsv.gz and model-best-pair.tsv for pair identities. Original files are retained. "+pairs.differingDoubletCalls()+" called doublets have a different pair label.");
        var counts=VireoAssignments.extract(work.resolve("donor_ids.tsv"),work.resolve("singlets.tsv"),barcodes);
        if (!donorNames.containsAll(counts.byLabel().keySet().stream().filter(s->!Set.of("doublet","unassigned").contains(s)).toList()))
            throw new IOException("Unknown singlet donor in assignments");
        RegenieRuntime.verify(hashes);
        return counts;
    }

    private static int runProcess(List<String> cmd,Path directory,Path log) throws IOException,InterruptedException {
        ProcessBuilder builder=new ProcessBuilder(cmd).directory(directory.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("MPLBACKEND","Agg");
        Process process=builder.start();
        try { return process.waitFor(); }
        catch (InterruptedException ex) { process.destroyForcibly(); Thread.currentThread().interrupt(); throw ex; }
    }
}
