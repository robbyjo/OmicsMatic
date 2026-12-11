/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.GsonBuilder;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.io.UncheckedIOException;
import java.io.Writer;
import java.net.URI;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Crosswalk between the four P011 sequencing submissions and the authors' released DLP+ cell support. */
final class MondrianStudy {
    static final String HELP = "mondrian study --runs ENA-TSV --out NEW [--runinfo NCBI.csv] "
            + "[--cell-support COLO320DM-destruct-reads-cells.csv[.gz]] [--bam-dir DIR]";
    private static final String PROJECT = "PRJNA1505691";
    private static final Map<String,String> CONDITIONS = Map.of(
            "SRR39951680", "1month_sgFANCM", "SRR39951681", "2month_RP2119",
            "SRR39951682", "2month_DMSO", "SRR39951683", "T0");
    private static final Set<String> OUTPUTS = Set.of("four-library-inputs.tsv", "cell-support.tsv", "summary.json");
    private static final String[] RUN_FIELDS = {"run_accession", "study_accession", "experiment_accession",
            "sample_accession", "sample_alias", "library_name", "library_layout", "library_strategy", "scientific_name",
            "instrument_model", "submitted_ftp", "submitted_bytes", "submitted_md5", "submitted_format",
            "fastq_ftp", "read_count", "base_count"};

    private record Run(String id, String library, String sample, String experiment, String alias, String ncbiLibrary,
                       String instrument, String bam, String ftp, String md5, long bytes, String fastqs,
                       long enaReads, long enaBases) {}
    private record Spots(long spots, long bases, long withMates) {}
    private final SortedMap<String,Run> runs = new TreeMap<>();
    private final Map<String,Spots> ncbi = new HashMap<>();
    private final Map<String,SortedMap<String,Long>> support = new HashMap<>();

    private MondrianStudy() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        if (Arrays.asList(raw).contains("--help")) { out.println(HELP); return 0; }
        try {
            Map<String,String> args = FollowupSupport.options(Arrays.copyOfRange(raw, 1, raw.length),
                    Set.of("runs", "out", "runinfo", "cell-support", "bam-dir"));
            Path dest = Path.of(FollowupSupport.required(args, "out"));
            int[] exit = {0};
            FollowupSupport.transaction(args, "mondrian-study", (stage, manifest) -> {
                var warnings = new ArrayList<String>();
                var study = new MondrianStudy();
                try {
                    study.readRuns(file(args, "runs"));
                    if (args.containsKey("runinfo")) study.readSpots(file(args, "runinfo"));
                    if (args.containsKey("cell-support")) study.readCells(file(args, "cell-support"));
                    var verified = new HashMap<String,Path>();
                    if (args.containsKey("bam-dir")) study.verifyBams(Path.of(args.get("bam-dir")), verified);
                    study.write(stage, verified, args, warnings);
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warnings.add("SKIP3. Restore the missing input " + missing.getFile()
                            + " and rerun into a fresh directory. Use --bam-dir only to verify complete local BAMs.");
                } catch (IOException | UncheckedIOException | IllegalArgumentException invalid) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + invalid.getMessage()
                            + ". Check the four P011 accessions, ENA columns and original study inputs, then retry in a fresh directory.");
                }
                if (exit[0] != 0) for (String name : OUTPUTS) Files.deleteIfExists(stage.resolve(name));
                String status = exit[0] == 3 ? "skipped" : exit[0] == 2 ? "failed" : "completed-with-warnings";
                Files.writeString(stage.resolve("WARNINGS.md"), String.join("\n\n", warnings) + "\n");
                json(stage.resolve("analysis-status.json"), Map.of("status", status, "exit_code", exit[0]));
                manifest.put("analysis_status", status); manifest.put("warnings", warnings);
            });
            err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (exit[0] == 0) out.println("Wrote P011 input crosswalk to " + dest);
            return exit[0];
        } catch (Exception ex) { err.println("FAIL2. " + ex.getMessage() + ". " + HELP); return 2; }
    }

    private static Path file(Map<String,String> args, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(args,key));
        if (!Files.exists(p)) throw new NoSuchFileException(p.toString());
        require(Files.isRegularFile(p), "Expected a regular file for --" + key);
        return p;
    }
    private static void require(boolean ok, String reason) {
        if (!ok) throw new IllegalArgumentException(reason);
    }
    private static long number(CSVRecord r, String key) {
        long n = Long.parseLong(r.get(key));
        require(n >= 0, "Negative " + key + " at record " + r.getRecordNumber());
        return n;
    }
    private static CSVParser open(Path file, char delimiter, String... columns) throws IOException {
        var fmt = CSVFormat.DEFAULT.builder().setDelimiter(delimiter).setHeader().setSkipHeaderRecord(true).get();
        var csv = fmt.parse(FollowupSupport.textReader(file));
        var header = csv.getHeaderNames();
        if (new HashSet<>(header).size() != header.size() || !header.containsAll(List.of(columns))) {
            csv.close(); throw new IllegalArgumentException("Missing or duplicate columns in " + file.getFileName()
                    + ". Required " + String.join(", ", columns));
        }
        return csv;
    }
    private static void checkRow(CSVRecord r) {
        require(r.isConsistent(), "Wrong column count at record " + r.getRecordNumber());
    }
    private static String token(CSVRecord r, String key) {
        String v = r.get(key);
        require(!v.isBlank() && v.chars().noneMatch(Character::isISOControl), "Invalid " + key + " at record " + r.getRecordNumber());
        return v;
    }
    private void readRuns(Path f) throws IOException {
        try (var csv = open(f, '\t', RUN_FIELDS)) {
            for (var r : csv) {
                checkRow(r);
                String id = r.get("run_accession"), condition = CONDITIONS.get(id);
                require(condition != null && PROJECT.equals(r.get("study_accession")), "Unexpected P011 study/run " + id);
                require("PAIRED".equals(r.get("library_layout")) && "WGS".equals(r.get("library_strategy"))
                        && "Homo sapiens".equals(r.get("scientific_name")) && "BAM".equals(r.get("submitted_format")),
                        "Expected a human paired WGS BAM at " + id);
                String library = "COLO320DM_" + condition, ncbiLibrary = token(r,"library_name");
                require(ncbiLibrary.endsWith("_" + library), "Submitted library and condition disagree at " + id);
                String ftp = token(r,"submitted_ftp");
                require(!ftp.contains(";"), "Expected one submitted BAM at " + id);
                URI url = URI.create(ftp.contains("://") ? ftp : "https://" + ftp);
                require(Set.of("https","http","ftp").contains(url.getScheme().toLowerCase(Locale.ROOT))
                        && "ftp.sra.ebi.ac.uk".equalsIgnoreCase(url.getHost()) && url.getPath().contains("/" + id + "/")
                        && url.getRawQuery() == null && url.getUserInfo() == null && url.getRawFragment() == null,
                        "Expected an ENA submitted URL for " + id);
                String name = url.getPath().substring(url.getPath().lastIndexOf('/') + 1);
                require(name.matches("[A-Za-z0-9._-]+\\.bam"), "Invalid submitted BAM basename at " + id);
                long bytes = number(r,"submitted_bytes"); String md5 = token(r,"submitted_md5").toLowerCase(Locale.ROOT);
                require(bytes > 0 && md5.matches("[0-9a-f]{32}"), "Invalid BAM size or MD5 at " + id);
                var run = new Run(id,library,token(r,"sample_accession"),token(r,"experiment_accession"),token(r,"sample_alias"),
                        ncbiLibrary,token(r,"instrument_model"),name,ftp,md5,bytes,r.get("fastq_ftp"),
                        number(r,"read_count"),number(r,"base_count"));
                require(runs.putIfAbsent(id,run) == null, "Duplicate run " + id);
            }
        }
        require(runs.keySet().equals(CONDITIONS.keySet()), "Expected the four P011 DLP+ runs SRR39951680–SRR39951683");
    }
    private void readSpots(Path f) throws IOException {
        try (var csv = open(f, ',', "Run","BioProject","Experiment","BioSample","SampleName","LibraryName",
                "LibraryLayout","Model","spots","bases","spots_with_mates")) {
            for (var row : csv) {
                checkRow(row);
                String id = row.get("Run"); Run r = runs.get(id);
                require(r != null && PROJECT.equals(row.get("BioProject")) && r.experiment.equals(row.get("Experiment"))
                        && r.sample.equals(row.get("BioSample")) && r.alias.equals(row.get("SampleName"))
                        && r.ncbiLibrary.equals(row.get("LibraryName")) && r.instrument.equals(row.get("Model"))
                        && "PAIRED".equals(row.get("LibraryLayout")), "SRA/ENA identities disagree at " + id);
                var s = new Spots(number(row,"spots"),number(row,"bases"),number(row,"spots_with_mates"));
                require(s.withMates <= s.spots && ncbi.putIfAbsent(id,s) == null, "Duplicate run or invalid mate count at " + id);
            }
        }
        require(ncbi.keySet().equals(runs.keySet()), "NCBI RunInfo lacks one or more of the four ENA runs");
    }
    private void readCells(Path f) throws IOException {
        for (Run r : runs.values()) support.put(r.library,new TreeMap<>());
        try (var csv = open(f, ',', "prediction_id","library","cell_id","comment")) {
            for (var row : csv) {
                checkRow(row);
                var group = support.get(row.get("library"));
                require(group != null, "Unknown published library at support record " + row.getRecordNumber());
                group.merge(token(row,"cell_id"), 1L, Long::sum);
            }
        }
    }
    private void verifyBams(Path directory, Map<String,Path> verified) throws IOException {
        if (!Files.exists(directory)) throw new NoSuchFileException(directory.toString());
        require(Files.isDirectory(directory), "--bam-dir must be a directory");
        byte[] buf = new byte[1024*1024];
        for (Run r : runs.values()) {
            Path path = directory.resolve(r.bam);
            if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
            require(Files.isRegularFile(path) && Files.size(path) == r.bytes, "Submitted size differs for " + r.bam);
            MessageDigest md5;
            try { md5 = MessageDigest.getInstance("MD5"); }
            catch (java.security.NoSuchAlgorithmException e) { throw new IOException("MD5 is unavailable",e); }
            try (InputStream in = Files.newInputStream(path)) {
                for (int n; (n=in.read(buf))!=-1;) md5.update(buf,0,n);
            }
            require(r.md5.equals(HexFormat.of().formatHex(md5.digest())), "Submitted MD5 differs for " + r.bam);
            verified.put(r.id,path.toAbsolutePath().normalize());
        }
    }
    private void write(Path stage, Map<String,Path> verified, Map<String,String> args, List<String> warnings) throws IOException {
        long bytes=0,spots=0,bases=0,rows=0,cells=0; int fastqRuns=0;
        try (Writer table=Files.newBufferedWriter(stage.resolve("four-library-inputs.tsv"));
             Writer roster=args.containsKey("cell-support") ? Files.newBufferedWriter(stage.resolve("cell-support.tsv")) : null) {
            line(table,"run_accession","condition","released_library","biosample","experiment","sample_alias","submitted_library",
                    "instrument","bam_filename","submitted_ftp","bam_bytes","bam_md5","verified_local_bam","ena_fastq_ftp",
                    "ena_read_count","ena_base_count","sra_spots","sra_bases","sra_spots_with_mates","released_cells","released_support_rows");
            if (roster!=null) line(roster,"run_accession","library","cell_id","released_support_rows");
            for (Run r : runs.values()) {
                Spots s=ncbi.get(r.id); long count=0;
                if (roster!=null) for (var cell : support.get(r.library).entrySet()) {
                    line(roster,r.id,r.library,cell.getKey(),cell.getValue()); count+=cell.getValue();
                }
                int c=roster==null?0:support.get(r.library).size();
                line(table,r.id,CONDITIONS.get(r.id),r.library,r.sample,r.experiment,r.alias,r.ncbiLibrary,r.instrument,
                        r.bam,r.ftp,r.bytes,r.md5,verified.get(r.id),r.fastqs,r.enaReads,r.enaBases,
                        s==null?null:s.spots,s==null?null:s.bases,s==null?null:s.withMates,roster==null?null:c,roster==null?null:count);
                bytes+=r.bytes; if (s!=null) {spots+=s.spots;bases+=s.bases;}
                if (!r.fastqs.isBlank()) fastqRuns++; rows+=count;cells+=c;
            }
        }
        var report=new LinkedHashMap<String,Object>();report.put("study",PROJECT);report.put("run_count",runs.size());
        report.put("submitted_bam_bytes",bytes);report.put("local_bams_md5_verified",verified.size());
        report.put("runs_with_ena_fastq_links",fastqRuns);
        if (!ncbi.isEmpty()) {report.put("ncbi_spots",spots);report.put("ncbi_bases",bases);}
        if (args.containsKey("cell-support")) {report.put("released_cell_library_pairs",cells);report.put("released_support_rows",rows);}
        var hashes=new TreeMap<String,String>();
        for (String key:List.of("runs","runinfo","cell-support")) if (args.containsKey(key)) hashes.put(key,FollowupSupport.hash(Path.of(args.get(key))));
        report.put("input_sha256",hashes);json(stage.resolve("summary.json"),report);
        warnings.add("P011 input review completed. For original per-cell alignment, supply paired FASTQs identified by cell, flowcell and lane, plus original cell metadata. "
                + fastqRuns + " of the four runs have ENA-generated FASTQ links. Population BAMs alone do not specify those inputs.");
        warnings.add("For a four-population joint call, retain all four submitted libraries and supply the compatible caller, reference and indexes. "
                + "The original public Mondrian tumour/normal workflow and its control describe a different sample layout.");
        if (args.containsKey("cell-support")) warnings.add("Released support counts include each source row, including repeated comments. "
                + "They measure published support records per cell. There may also be sequenced cells without a released support record.");
    }
    private static void line(Writer w,Object... values) throws IOException {
        String[] fields=new String[values.length];
        for(int i=0;i<fields.length;i++) fields[i]=Objects.toString(values[i],"");
        FollowupSupport.row(w,fields);
    }
    private static void json(Path f,Object value) throws IOException {
        Files.writeString(f,new GsonBuilder().setPrettyPrinting().create().toJson(value) + "\n");
    }
}
