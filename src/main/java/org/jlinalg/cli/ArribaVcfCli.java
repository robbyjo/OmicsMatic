/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.reference.BlockCompressedIndexedFastaSequenceFile;
import htsjdk.samtools.reference.FastaSequenceIndex;
import htsjdk.samtools.reference.FastaSequenceIndexCreator;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.GZIIndex;
import java.io.BufferedInputStream;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Native counterpart of Arriba 2.3.0 scripts/convert_fusions_to_vcf.sh. */
final class ArribaVcfCli {
    private static final String HEADER = """
            ##fileformat=VCFv4.3
            ##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
            ##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of mate breakends">
            ##INFO=<ID=GENE_NAME,Number=.,Type=String,Description="Name of gene hit by breakpoint">
            ##INFO=<ID=GENE_ID,Number=.,Type=String,Description="ID of gene hit by breakpoint">
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
            """;
    private static final Map<Integer,String> COLUMNS = Map.ofEntries(
            Map.entry(0,"#gene1"), Map.entry(1,"gene2"), Map.entry(2,"strand1(gene/fusion)"),
            Map.entry(4,"breakpoint1"), Map.entry(5,"breakpoint2"), Map.entry(6,"site1"), Map.entry(7,"site2"),
            Map.entry(14,"confidence"), Map.entry(20,"gene_id1"), Map.entry(21,"gene_id2"),
            Map.entry(24,"direction1"), Map.entry(25,"direction2"), Map.entry(27,"fusion_transcript"));
    private record End(String chrom, String pos, String site, String gene, String id, boolean downstream, String ref) {
        String tag() { return chrom + ":" + pos; }
        String bracket() { String b = downstream ? "]" : "["; return b + tag() + b; }
        String allele(String bases, End other) {
            String mate = other.bracket();
            return downstream ? bases + mate : mate + bases;
        }
        void emit(BufferedWriter writer, String name, String mate, String alt, String quality) throws IOException {
            boolean intergenic = site.equals("intergenic");
            String info = "SVTYPE=BND;MATEID=" + mate + ";GENE_NAME=" + (intergenic ? "" : gene)
                    + ";GENE_ID=" + (intergenic ? "" : id);
            writer.write(String.join("\t", chrom, pos, name, ref, alt, quality, "PASS", info));
            writer.write('\n');
        }
    }

    private ArribaVcfCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) {
            out.println("""
                    arriba-vcf --input fusions.tsv[.gz] --assembly reference.fa --out NEW_DIR
                    Converts Arriba 2.3.0 passing predictions into paired VCF 4.3 breakends using native Java.
                    Supply the same assembly and contig names as the original caller. Plain and BGZF FASTA are supported.
                    Each fusion yields two reciprocal records in results/fusions.vcf. See WARNINGS.md on failure.
                    """);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input", "assembly", "out"));
            int[] code = {0};
            transaction(opts, "arriba-vcf", (dir, manifest) -> {
                Path stage = dir.resolve("fusions.vcf.tmp");
                try {
                    Path calls = CommotCli.inputFile(opts, "input");
                    Path fasta = CommotCli.inputFile(opts, "assembly");
                    var fingerprints = new LinkedHashMap<Path,String>();
                    String original = (String) ((Map<?,?>) manifest.get("input_sha256")).get("input");
                    if (original == null) throw new IOException("The fusion input changed before analysis.");
                    fingerprints.put(calls, original);
                    fingerprints.put(fasta, hash(fasta));
                    long n;
                    try (var reader = textReader(calls); var reference = reference(fasta, fingerprints);
                         var writer = Files.newBufferedWriter(stage, StandardCharsets.UTF_8)) {
                        String line = reader.readLine();
                        if (line == null) throw new IOException("Missing Arriba TSV header.");
                        String[] cols = line.split("\t", -1);
                        for (var expected : COLUMNS.entrySet()) {
                            if (cols.length <= expected.getKey() || !cols[expected.getKey()].equals(expected.getValue()))
                                throw new IOException("Expected an Arriba 2.3.0 header with " + expected.getValue()
                                        + " at column " + (expected.getKey()+1) + ". Supply the original passing TSV.");
                        }
                        writer.write(HEADER);
                        n = 0;
                        while ((line = reader.readLine()) != null) {
                            n++;
                            String[] cells = line.split("\t", -1);
                            if (cells.length != cols.length) throw new IOException("Column count differs at TSV line " + (n+1));
                            try {
                                fusion(cells, n, reference, writer);
                            } catch (IllegalArgumentException | IOException ex) {
                                throw new IOException("TSV line " + (n+1) + ": " + ex.getMessage(), ex);
                            }
                        }
                    }
                    // Check sidecar checksums as well. A changed index can produce an incorrect reference allele.
                    RegenieRuntime.verify(fingerprints);
                    var inputs = new LinkedHashMap<String,String>();
                    fingerprints.forEach((path, digest) -> inputs.put(path.toString(), digest));
                    manifest.put("source_files_sha256", inputs);
                    manifest.put("source_converter_version", "2.3.0");
                    manifest.put("fusions", n);
                    manifest.put("breakends", Math.multiplyExact(n, 2L));
                    Files.move(stage, Files.createDirectory(dir.resolve("results")).resolve("fusions.vcf"));
                    manifest.put("analysis_status", "completed");
                } catch (IOException | RuntimeException ex) {
                    Files.deleteIfExists(stage);
                    String message = "ERROR. " + ex.getMessage()
                            + "\nCheck the Arriba 2.3.0 passing TSV and its matching FASTA/indices, then rerun in a new output directory.";
                    Files.writeString(dir.resolve("WARNINGS.md"), "# Warnings and required actions\n\n" + message + "\n");
                    manifest.put("analysis_status", "failed");
                    err.println(message);
                    code[0] = 2;
                }
            });
            if (code[0] == 0) out.println("Wrote " + opts.get("out") + "/results/fusions.vcf");
            return code[0];
        } catch (Exception ex) {
            err.println("ERROR. " + ex.getMessage());
            return 2;
        }
    }

    private static ReferenceSequenceFile reference(Path fasta, Map<Path,String> hashes) throws IOException {
        boolean compressed;
        try (var stream = new BufferedInputStream(Files.newInputStream(fasta))) {
            stream.mark(2); compressed = stream.read() == 31 && stream.read() == 139; stream.reset();
            if (compressed && !BlockCompressedInputStream.isValidFile(stream))
                throw new IOException("Use plain or BGZF FASTA. Ordinary gzip does not support indexed breakpoint lookup.");
        }
        Path fai = Path.of(fasta + ".fai");
        FastaSequenceIndex index;
        if (Files.exists(fai)) {
            hashes.put(fai, hash(fai));
            index = new FastaSequenceIndex(fai);
        } else {
            index = FastaSequenceIndexCreator.buildFromFasta(fasta);
        }
        if (!compressed) return new IndexedFastaSequenceFile(fasta, index);
        Path gzi = Path.of(fasta + ".gzi");
        if (Files.exists(gzi)) {
            hashes.put(gzi, hash(gzi));
            return new BlockCompressedIndexedFastaSequenceFile(fasta, index, GZIIndex.loadIndex(gzi));
        }
        return new BlockCompressedIndexedFastaSequenceFile(fasta, index, GZIIndex.buildIndex(fasta));
    }

    private static void fusion(String[] cells, long number, ReferenceSequenceFile reference, BufferedWriter out) throws IOException {
        End a = end(cells, 0, reference);
        End b = end(cells, 1, reference);
        String q = switch (cells[14]) {
            case "high" -> "5";
            case "medium" -> "2";
            case "low" -> "0.5";
            case "." -> ".";
            default -> throw new IOException("Unknown Arriba confidence " + cells[14]);
        };
        String transcript = cells[27];
        int last = transcript.lastIndexOf('|');
        int previous = last < 0 ? -1 : transcript.lastIndexOf('|', last-1);
        String insertion = previous < 0 ? "" : transcript.substring(previous+1, last).toUpperCase(Locale.ROOT);
        if (cells[2].endsWith("/-")) insertion = complement(insertion);
        String firstBases = a.ref + insertion;
        String secondBases = insertion + b.ref;
        if (!a.downstream) firstBases = new StringBuilder(firstBases).reverse().toString();
        if (b.downstream) secondBases = new StringBuilder(secondBases).reverse().toString();
        a.emit(out, number+"a", number+"b", a.allele(firstBases,b), q);
        b.emit(out, number+"b", number+"a", b.allele(secondBases,a), q);
    }

    private static End end(String[] cells, int side, ReferenceSequenceFile reference) throws IOException {
        String breakpoint = cells[4+side];
        int colon = breakpoint.lastIndexOf(':');
        if (colon <= 0 || colon == breakpoint.length()-1) throw new IOException("Invalid breakpoint " + breakpoint);
        String chrom = breakpoint.substring(0,colon);
        String pos = breakpoint.substring(colon+1);
        long position = Long.parseLong(pos);
        if (position < 1) throw new IOException("Breakpoint must be one-based and positive: " + breakpoint);
        String direction = cells[24+side];
        if (!direction.equals("upstream") && !direction.equals("downstream"))
            throw new IOException("Invalid breakend direction " + direction);
        String base = reference.getSubsequenceAt(chrom, position, position).getBaseString().toUpperCase(Locale.ROOT);
        if (base.length() != 1) throw new IOException("No reference base for " + breakpoint);
        return new End(chrom,pos,cells[6+side],cells[side],cells[20+side],direction.equals("downstream"),base);
    }

    private static String complement(String sequence) {
        StringBuilder out = new StringBuilder(sequence.length());
        for (int i = 0; i < sequence.length(); i++) {
            char c = sequence.charAt(i);
            out.append(switch (c) { case 'A' -> 'T'; case 'T' -> 'A'; case 'C' -> 'G'; case 'G' -> 'C'; default -> c; });
        }
        return out.toString();
    }
}
