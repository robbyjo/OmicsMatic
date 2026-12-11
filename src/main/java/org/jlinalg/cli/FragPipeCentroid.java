/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamConstants;
import javax.xml.stream.XMLStreamReader;

/** Runs the unmodified FragPipe 24 check used by the CheckCentroid workflow step. */
final class FragPipeCentroid {
    private FragPipeCentroid() {}

    private static final String WRAPPER = "69e9eb38a0bbd3117b378886bfb30a3a79b7d5e8d133a7db945cd612e65b79de";
    private static final String READER = "be2fa172d5c0d9011fc6f31df8c592d6b22f9b702c76122f90ff694ea2f7d40f";
    private static final String HELP = """
            fragpipe check-centroid-original --input FILE.mzML|FILE.mzXML --fragpipe-dir FRAGPIPE_24 --out NEW
                    [--threads N] [--timeout-seconds N]
            Runs the original FragPipe 24.0 CheckCentroid on one spectrum file using its supplied reader.
            centroid.tsv reports the original pass or profile finding; original.log retains the diagnostic.
            An upstream pass includes spectra accepted by the original spacing heuristic or skipped by its reader.
            For Thermo RAW data, supply the converted mzML or mzXML. The input and runtime JARs remain private.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input","fragpipe-dir","out","threads","timeout-seconds"));
            return VariantScoreAnalysis.execute("FragPipe", "check-centroid-original", opts, out, err,
                    (work, manifest, warnings) -> analyze(opts, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See fragpipe check-centroid-original --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        Path install = Path.of(FollowupSupport.required(opts,"fragpipe-dir")).toAbsolutePath().normalize();
        int threads = FollowupSupport.integer(opts,"threads",1,1,1024);
        int seconds = FollowupSupport.integer(opts,"timeout-seconds",1800,1,86400);
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Restore the spectrum file and set --input");
        String filename = input.getFileName().toString().toLowerCase(Locale.ROOT);
        boolean mzml = filename.endsWith(".mzml");
        if (!mzml && !filename.endsWith(".mzxml"))
            throw new IllegalArgumentException("Supply an uncompressed .mzML or .mzXML spectrum file");
        Path wrapper = verified(install.resolve("lib/fragpipe-24.0.jar"),WRAPPER);
        Path reader = verified(install.resolve("tools/batmass-io-1.36.5.jar"),READER);
        ScanCounts counts = countScans(input, mzml);
        String javaName = File.separatorChar == '\\' ? "java.exe" : "java";
        Path java = Path.of(System.getProperty("java.home"), "bin", javaName);
        Path log = work.resolve("original.log");
        var process = new ProcessBuilder(java.toString(), "-cp", wrapper + File.pathSeparator + reader,
                "org.nesvilab.fragpipe.util.CheckCentroid", input.toString(), Integer.toString(threads))
                .directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            if (!process.waitFor(seconds, TimeUnit.SECONDS))
                throw new IllegalArgumentException("Original CheckCentroid exceeded --timeout-seconds. Increase the limit or inspect the file");
        } finally {
            if (process.isAlive()) {
                process.destroyForcibly();
                process.waitFor();
            }
        }
        int exit = process.exitValue();
        boolean done = false, profile = false;
        String last = "";
        try (var lines = Files.newBufferedReader(log, StandardCharsets.UTF_8)) {
            String line;
            while ((line = lines.readLine()) != null) {
                if (!line.isBlank()) last = line;
                if (line.matches("^Done in [0-9]+\\.[0-9]+ s\\.$")) done = true;
                if (line.startsWith(input + " has non-centroid scans.")) profile = true;
            }
        }
        String status;
        if (exit == 0 && done && !profile) status = "upstream_pass";
        else if (exit == 1 && profile && !done) {
            status = "profile_detected";
            warnings.add("FragPipe detected non-centroid spectra. Apply the appropriate peak-picking conversion to the source file before workflows requiring centroid data.");
        } else throw new IllegalArgumentException("Original CheckCentroid exited " + exit + " without a classified result. Inspect the spectrum encoding and FragPipe installation. " + last);
        if (manifest.get("input_sha256") instanceof Map<?,?> hashes && !FollowupSupport.hash(input).equals(hashes.get("input")))
            throw new IllegalArgumentException("Input changed while reading. Retry with a stable file");
        Files.writeString(work.resolve("centroid.tsv"), "status\tscan_elements\tdeclared_empty_scans\toriginal_exit\n"
                + status + "\t" + counts.total() + "\t" + counts.empty() + "\t" + exit + "\n");
        manifest.put("fragpipe_version","24.0");
        manifest.put("fragpipe_sha256",WRAPPER);
        manifest.put("batmass_reader_sha256",READER);
        manifest.put("threads", threads);
    }

    private static Path verified(Path jar, String hash) throws Exception {
        if (!Files.isRegularFile(jar)) throw new VariantScoreAnalysis.Unavailable("Supply the original FragPipe 24.0 installation containing " + jar.getFileName() + " with --fragpipe-dir");
        if (!hash.equals(FollowupSupport.hash(jar))) throw new IllegalArgumentException("Unexpected " + jar.getFileName() + ". Use the unmodified supported FragPipe 24.0 release");
        return jar;
    }

    private record ScanCounts(long total, long empty) {}
    private static ScanCounts countScans(Path file, boolean mzml) throws Exception {
        var factory = XMLInputFactory.newFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD, false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES, false);
        long total = 0, empty = 0;
        boolean root = false;
        String element = mzml ? "spectrum" : "scan";
        try (var stream = Files.newInputStream(file)) {
            XMLStreamReader xml = factory.createXMLStreamReader(stream);
            try {
                while (xml.hasNext()) {
                    int event = xml.next();
                    if (event == XMLStreamConstants.DTD) throw new IllegalArgumentException("Spectrum XML must not contain a document type declaration");
                    if (event != XMLStreamConstants.START_ELEMENT) continue;
                    String name = xml.getLocalName();
                    if (!root) {
                        root = true;
                        if (!(mzml ? Set.of("indexedmzML", "mzML").contains(name) : name.equals("mzXML")))
                            throw new IllegalArgumentException("File extension and spectrum XML root disagree");
                    }
                    if (!name.equals(element)) continue;
                    total++;
                    String length = xml.getAttributeValue(null, mzml ? "defaultArrayLength" : "peaksCount");
                    if (length != null) {
                        int n = Integer.parseInt(length);
                        if (n < 0) throw new IllegalArgumentException("Negative peak count in " + element + " " + total);
                        if (n == 0) empty++;
                    }
                }
            } finally { xml.close(); }
        }
        if (total == empty) throw new IllegalArgumentException("No spectrum with measured or unspecified peak count. Supply a nonempty spectrum file");
        return new ScanCounts(total, empty);
    }
}
