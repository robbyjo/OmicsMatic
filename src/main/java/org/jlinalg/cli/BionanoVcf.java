/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Executes Bionano's original SMAP-to-VCF converter with explicit, matched input files. */
final class BionanoVcf {
    private BionanoVcf() { }
    static final String HELP = """
            bionano smap-to-vcf --input FILE.smap --reference FILE.cmap --xmap FILE.xmap
              --accession ASSEMBLY.VERSION --sample ID --out NEW [--experiment-id 1]
              [--python PATH_TO_PYTHON2.7] [--script smap_to_vcf_v2.py] [--timeout-seconds 3600]
            BIONANO_PYTHON2 and BIONANO_SMAP2VCF can supply private installation paths.
            Produces the upstream calls.vcf and original.log. Use the CMAP and XMAP matched to the SMAP.
            """;

    static void run(Map<String,String> opts, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String accession = FollowupSupport.required(opts,"accession"), sample = FollowupSupport.required(opts,"sample");
        if (!accession.matches("GC[AF]_[0-9]+\\.[0-9]+")) throw new IllegalArgumentException("specify a versioned GCA or GCF assembly accession");
        if (sample.isBlank() || sample.chars().anyMatch(Character::isWhitespace)) throw new IllegalArgumentException("sample must be a single VCF column name");
        String id = opts.getOrDefault("experiment-id","1");
        if (!id.matches("[0-9]+")) throw new IllegalArgumentException("experiment-id must be numeric");
        Path smap = input(FollowupSupport.required(opts,"input"),"input SMAP");
        Path ref = input(FollowupSupport.required(opts,"reference"),"matched reference CMAP");
        Path xmap = input(FollowupSupport.required(opts,"xmap"),"matched XMAP");
        Path script = input(opts.getOrDefault("script",System.getenv("BIONANO_SMAP2VCF")),"original smap_to_vcf_v2.py (--script or BIONANO_SMAP2VCF)");
        Path python = input(opts.getOrDefault("python",System.getenv("BIONANO_PYTHON2")),"Python 2.7 interpreter (--python or BIONANO_PYTHON2)");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        Path log = work.getParent().resolve("original.log");
        String scriptHash = FollowupSupport.hash(script);
        manifest.put("converter_sha256",scriptHash);
        manifest.put("python_sha256",FollowupSupport.hash(python));
        manifest.put("reference_sha256",FollowupSupport.hash(ref));
        manifest.put("xmap_sha256",FollowupSupport.hash(xmap));
        if (!scriptHash.equals("a13d08f8d23e12afc7f3062717019affa77b50c5cb6318f336d1c261cf541f90"))
            warnings.add("The converter differs from the validated revision. Check the reported version and compare the VCF before reuse.");
        List<String> command = List.of(python.toString(),script.toString(),"-s",smap.toString(),"-r",ref.toString(),
                "-x",xmap.toString(),"-n",sample,"-o",work.resolve("calls").toString(),"-a",accession,"-b","True","-i",id);
        manifest.put("arguments",command);
        try {
            FollowupSupport.process(command,work,timeout);
        } finally {
            if (Files.exists(work.resolve("external.log"))) Files.move(work.resolve("external.log"),log);
        }
        long warningLines = 0, errorLines = 0;
        try (var messages = Files.newBufferedReader(log)) {
            String message;
            while ((message = messages.readLine()) != null) {
                String upper = message.stripLeading().toUpperCase(Locale.ROOT);
                if (upper.startsWith("WARNING")) warningLines++;
                else if (upper.startsWith("ERROR")) errorLines++;
            }
        }
        manifest.put("original_warning_lines",warningLines);
        manifest.put("original_error_lines",errorLines);
        if (errorLines > 0) throw new IOException("original converter logged " + errorLines + " errors. Inspect original.log and the matched inputs");
        if (warningLines > 0) warnings.add("Original converter logged " + warningLines
                + " warnings. Review original.log for affected records and coordinates before using calls.vcf.");
        Path result = work.resolve("calls.vcf");
        if (!Files.isRegularFile(result)) throw new IOException("original converter produced no VCF. Inspect original.log");
        long records = 0;
        boolean format = false, assembly = false, columns = false;
        try (var reader = Files.newBufferedReader(result)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith("##fileformat=VCFv4.")) format = true;
                else if (line.equals("##reference=" + accession)) assembly = true;
                else if (line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")) {
                    String[] header = line.stripTrailing().split("\t",-1);
                    if (header.length != 8 && !(header.length == 10 && header[8].equals("FORMAT") && header[9].equals(sample)))
                        throw new IOException("unexpected original VCF sample columns; inspect original.log");
                    columns = true;
                } else if (!line.isBlank() && !line.startsWith("#")) {
                    if (!columns || line.split("\t",-1).length < 8) throw new IOException("malformed original VCF data");
                    records++;
                }
            }
        }
        if (!(format && assembly && columns)) throw new IOException("incomplete original VCF header or reference mismatch. Inspect original.log");
        manifest.put("vcf_records",records);
        if (records == 0) warnings.add("The converter emitted a VCF header with zero calls. Check original.log and the source SMAP.");
    }

    private static Path input(String value,String purpose) throws IOException {
        if (value == null || value.isBlank()) throw new VariantScoreAnalysis.Unavailable("Supply " + purpose);
        Path f = Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(f)) throw new VariantScoreAnalysis.Unavailable("Supply " + purpose + " at " + f);
        return f;
    }
}
