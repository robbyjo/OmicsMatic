/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.VariantScoreAnalysis.Unavailable;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.KingRobustKinship;

/** Optional user-supplied Windows KING 2.2.7. Only the requested original report is admitted. */
final class KingCohortRuntime {
    private KingCohortRuntime() { }
    private static final String PROFILE = "2.2.7-windows";
    private static final Set<String> BASES = Set.of("A","C","G","T");

    static Path run(Path input, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings, Map<String,String> expected) throws Exception {
        String report = FollowupSupport.required(opts,"report");
        List<String> method = switch (report) {
            case "seg" -> List.of("--ibdseg","--degree","2");
            case "con" -> List.of("--duplicate");
            default -> throw new IOException("Choose --report seg or con for original KING 2.2.7");
        };
        int seconds = AnalysisFileSupport.positive(opts.getOrDefault("timeout","3600"), "--timeout");
        if (!System.getProperty("os.name","").toLowerCase(Locale.ROOT).startsWith("windows")
                || !Set.of("amd64","x86_64").contains(System.getProperty("os.arch","").toLowerCase(Locale.ROOT)))
            throw new Unavailable("KING 2.2.7 execution requires Windows x86-64. Supply an existing report instead");
        String supplied = opts.get("king");
        if (supplied == null || supplied.isBlank() || !Files.isRegularFile(Path.of(supplied)))
            throw new Unavailable("Supply --king with the path to your private academic Windows KING 2.2.7 executable");
        Pin exe = Pin.read(Path.of(supplied).toRealPath());
        var known = KingHistoricalProfiles.get(PROFILE).executable();
        if (exe.initial().size() != known.bytes() || !exe.sha256().equals(known.sha256()))
            throw new IOException("Unrecognized --king executable. Check the original Windows KING 2.2.7 SHA-256");
        if (!Files.isExecutable(exe.path()))
            throw new Unavailable("Check permission to run the named KING executable or use an existing report");
        String name = input.getFileName().toString();
        if (!name.toLowerCase(Locale.ROOT).endsWith(".bed") || name.length() <= 4)
            throw new IOException("Supply --input with the original PLINK .bed file, alongside its .bim and .fam");
        String base = name.substring(0, name.length()-4);
        var sources = List.of(Pin.read(input), Pin.read(input.resolveSibling(base+".bim")),
                              Pin.read(input.resolveSibling(base+".fam")));
        var args = new ArrayList<>(List.of("-b","cohort.bed"));
        args.addAll(method);
        args.addAll(List.of("--prefix","report"));
        manifest.put("king_profile",PROFILE);
        manifest.put("king_executable_sha256",exe.sha256());
        manifest.put("king_arguments",List.copyOf(args));
        manifest.put("king_timeout_seconds",seconds);

        Path staging = Files.createTempDirectory(dir,"king-private-");
        try {
            var staged = new ArrayList<Pin>();
            var extensions = List.of("bed","bim","fam");
            for (int i=0; i<sources.size(); i++) {
                Pin source = sources.get(i);
                String ext = extensions.get(i);
                Pin copy = Pin.read(Files.copy(source.path(),staging.resolve("cohort."+ext)));
                if (!copy.sha256().equals(source.sha256())) throw new IOException("Changed KING input during staging: "+ext);
                source.check();
                staged.add(copy);
                manifest.put("king_"+ext+"_sha256",source.sha256());
            }
            validate(staging.resolve("cohort"),expected,manifest);
            args.add(0,exe.path().toString());
            Path log = staging.resolve("original.log");
            unchanged(exe);
            for (Pin file : staged) file.check();
            int exit = AnalysisFileSupport.process(args,log,staging,seconds);
            manifest.put("king_exit_code",exit);
            unchanged(exe);
            for (Pin file : sources) unchanged(file);
            for (Pin file : staged) unchanged(file);
            if (exit != 0) throw new IOException("KING 2.2.7 exited with code "+exit+". Check the BED fileset and runtime");
            boolean noDuplicates = checkLog(log);
            manifest.put("king_log_sha256",FollowupSupport.hash(log));
            Files.copy(log,dir.resolve("original.log"));
            Path result = staging.resolve("report."+report);
            if (report.equals("con") && noDuplicates && !Files.exists(result,LinkOption.NOFOLLOW_LINKS)) {
                manifest.put("king_no_duplicates_reported",true);
                throw new Unavailable("KING reported no duplicates at its default concordance cutoff and produced no .con. "
                        + "Skip adjudication. No roster decisions can be inferred from an absent report");
            }
            if (!Files.isRegularFile(result,LinkOption.NOFOLLOW_LINKS) || Files.size(result)==0)
                throw new IOException("KING produced no usable ."+report+". Check the marker panel and requested operation");
            if (report.equals("con")) manifest.put("king_no_duplicates_reported",noDuplicates);
            Pin original = Pin.read(result);
            if (report.equals("con")) {
                int count = auditCon(staging.resolve("cohort"),result);
                if (noDuplicates != (count == 0))
                    throw new IOException("KING log and duplicate row count disagree. Check the original run");
                manifest.put("king_duplicate_pairs_recounted",count);
            }
            Path copy = Files.copy(result,dir.resolve("original."+report));
            if (!original.sha256().equals(FollowupSupport.hash(copy)))
                throw new IOException("Original KING report changed while being saved");
            original.check();
            manifest.put("king_report_sha256",original.sha256());
            warnings.add("Protect original."+report+" and original.log. Review the KING 2.2.7 candidates against cohort "
                    + "records before assigning identity. A genetic match may also be a monozygotic twin.");
            return copy;
        } finally {
            FollowupSupport.removeTree(staging);
        }
    }

    private static void unchanged(Pin file) throws IOException {
        file.check();
        if (!file.sha256().equals(FollowupSupport.hash(file.path())))
            throw new IOException("KING runtime or input content changed during analysis: "+file.path());
    }

    // Recount returned candidates only. A .con file does not enumerate every possible pair.
    private static int auditCon(Path prefix, Path file) throws IOException {
        try (var bed = PlinkBedDataset.open(prefix, Set.of());
             var table = AnalysisFileSupport.open(file,"FID1","ID1","FID2","ID2","N",
                     "N_IBS0","N_IBS1","N_IBS2","Concord","HomConc","HetConc")) {
            var index = new java.util.HashMap<String,Integer>();
            for (int i=0; i<bed.samples().size(); i++) {
                var s = bed.samples().get(i);
                index.put(s.familyId()+"\t"+s.individualId(), i);
            }
            var rows = new ArrayList<org.apache.commons.csv.CSVRecord>();
            var targets = new ArrayList<KingRobustKinship.Pair>();
            var seen = new HashSet<Long>();
            for (var row : table) {
                Integer a = index.get(row.get("FID1")+"\t"+row.get("ID1"));
                Integer b = index.get(row.get("FID2")+"\t"+row.get("ID2"));
                if (a == null || b == null || a.equals(b)
                        || !seen.add(((long)Math.min(a,b) << 32) | Math.max(a,b)))
                    throw new IOException("Unexpected or repeated KING duplicate pair at row "+row.getRecordNumber());
                rows.add(row);
                targets.add(new KingRobustKinship.Pair(a,b));
            }
            if (rows.isEmpty()) return 0; // The original no-duplicates result contains a valid header.
            var counter = new KingRobustKinship.Accumulator(bed.samples().size(),targets,
                    Math.toIntExact(bed.variantCount()),256L << 20);
            for (long i=0; i<bed.variantCount(); i++) counter.acceptPackedBed(bed.readPackedRow(i));
            counter.finish();
            for (int i=0; i<rows.size(); i++) {
                var r = rows.get(i);
                var c = counter.estimate(i).counts();
                if (Long.parseLong(r.get("N")) != c.jointlyCalled()
                        || Long.parseLong(r.get("N_IBS0")) != c.oppositeHomozygotes()
                        || Long.parseLong(r.get("N_IBS1")) != c.ibs1()
                        || Long.parseLong(r.get("N_IBS2")) != c.ibs2())
                    throw new IOException("KING .con counts disagree with joint BED calls at row "+(i+1));
                checkRatio(r,"Concord",c.ibs2(),c.jointlyCalled());
                checkRatio(r,"HomConc",c.sameHomozygotes(),c.sameHomozygotes()+c.oppositeHomozygotes());
                checkRatio(r,"HetConc",c.bothHeterozygous(),c.bothHeterozygous()+c.ibs1());
            }
            return rows.size();
        }
    }

    private static void checkRatio(org.apache.commons.csv.CSVRecord r, String name,
                                   long numerator, long denominator) throws IOException {
        double v = AnalysisFileSupport.number(r.get(name),name);
        if (denominator == 0 || Math.abs(v - (double)numerator/denominator) > 0.000005000001)
            throw new IOException("Unassessable or inconsistent KING "+name+" at row "+r.getRecordNumber());
    }

    private static boolean checkLog(Path log) throws IOException {
        boolean banner = false, ended = false, noDuplicates = false;
        // Keep the original log bytes. The status markers are ASCII even on Windows.
        try (var reader = Files.newBufferedReader(log,StandardCharsets.ISO_8859_1)) {
            for (String line; (line=reader.readLine())!=null;) {
                banner |= line.startsWith("KING 2.2.7 ");
                ended |= line.contains("KING ends at ");
                noDuplicates |= line.contains("No duplicates are found with heterozygote concordance rate > 80%.");
                if (line.contains("FATAL ERROR") || line.contains("carried out instead") || line.contains("is replaced with"))
                    throw new IOException("KING failed or substituted another operation. Review the inputs and requested report");
            }
        }
        if (!banner || !ended) throw new IOException("Missing KING 2.2.7 version or completion message. Check the private runtime");
        return noDuplicates;
    }

    private static void validate(Path prefix, Map<String,String> expected, Map<String,Object> manifest) throws IOException {
        // The BED reader checks unique FID/IID pairs, the complete file dimensions and variant-major layout.
        try (var data = PlinkBedDataset.open(prefix,Set.of());
             var reader = Files.newBufferedReader(Path.of(prefix+".bim"))) {
            if (data.samples().size()<2 || data.samples().size()!=expected.size())
                throw new IOException("KING requires at least two participants and a roster matching the complete FAM");
            for (var sample : data.samples())
                if (!expected.containsKey(sample.familyId()+"\t"+sample.individualId()))
                    throw new IOException("Roster and FAM differ. Check every exact FID/IID pair");
            int chromosome = 0;
            long bp = 0, ordinal = 0;
            var ids = new HashSet<String>();
            for (String line; (line=reader.readLine())!=null;) {
                String[] row = line.strip().split("[ \\t]+");
                if (row.length!=6 || !row[0].matches("[1-9]|1[0-9]|2[0-2]") || !ids.add(row[1])
                        || !BASES.contains(row[4]) || !BASES.contains(row[5]) || row[4].equals(row[5]))
                    throw new IOException("KING requires unique autosomal SNP IDs and distinct A/C/G/T alleles at BIM row "+(ordinal+1));
                int chr = Integer.parseInt(row[0]);
                long position = Long.parseLong(row[3]);
                if (position<=0 || chr<chromosome || chr==chromosome && position<=bp)
                    throw new IOException("Supply strictly coordinate-sorted unique positive autosomal loci at BIM row "+(ordinal+1));
                if (data.samples().size()%4!=0) data.readPackedRow(ordinal); // Check the unused padding bits.
                chromosome=chr;
                bp=position;
                ordinal++;
            }
            if (ordinal!=data.variantCount()) throw new IOException("BIM changed during KING admission");
            manifest.put("king_samples",data.samples().size());
            manifest.put("king_variants",ordinal);
        }
    }
}
