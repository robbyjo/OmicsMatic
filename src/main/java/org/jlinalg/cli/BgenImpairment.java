/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.*;

final class BgenImpairment {
    static final String METADATA =
            "Pseudovariants containing DeepRVAT gene impairment scores. One pseudovariant per"
                + " gene.";

    private BgenImpairment() {}

    private interface Visit {
        void row(String id, double[] values) throws IOException;
    }

    static long write(
            Path scores,
            boolean longFormat,
            List<BgenWriterInput.Gene> genes,
            int repeat,
            boolean average,
            Path dir,
            Map<String, Object> meta,
            List<String> warnings)
            throws Exception {
        var ids = new LinkedHashSet<String>();
        boolean checkpoints;
        try (var reader = FollowupSupport.textReader(scores)) {
            checkpoints =
                    read(
                            reader,
                            genes,
                            longFormat,
                            repeat,
                            average,
                            false,
                            (id, ignored) -> {
                                if (id.chars().anyMatch(Character::isWhitespace) || id.isBlank())
                                    throw new IOException(
                                            "Oxford sample IDs must be nonempty and contain no"
                                                + " whitespace");
                                if (!ids.add(id))
                                    throw new IOException("Duplicate or disordered sample: " + id);
                            });
        }
        if (ids.isEmpty()) throw new IOException("Empty impairment score matrix");
        List<String> samples = List.copyOf(ids);
        var vars = genes.stream().map(BgenWriterInput.Gene::variant).toList();
        Path temp = dir.resolve("transpose.tmp");
        long bytes =
                Math.multiplyExact(8L, Math.multiplyExact((long) genes.size(), samples.size()));
        if (Files.getFileStore(dir).getUsableSpace() < bytes)
            throw new IOException(
                    "Need "
                            + bytes
                            + " temporary bytes to transpose these scores; choose an output volume"
                            + " with enough free space");
        long missing;
        try (var store =
                FileChannel.open(
                        temp,
                        StandardOpenOption.CREATE_NEW,
                        StandardOpenOption.READ,
                        StandardOpenOption.WRITE)) {
            var tiled = new Transpose(store, samples, genes.size());
            try (var reader = FollowupSupport.textReader(scores)) {
                read(reader, genes, longFormat, repeat, average, true, tiled::accept);
            }
            tiled.flush();
            if (tiled.total != samples.size() || store.size() != bytes)
                throw new IOException("Score axes changed during input");
            var buffer = ByteBuffer.allocate(65536);
            missing =
                    BgenLayout2.write(
                            dir.resolve("data.bgen"),
                            samples,
                            vars,
                            METADATA,
                            16,
                            "zstd",
                            false,
                            (j, block) -> {
                                store.position(Math.multiplyExact(8L * j, samples.size()));
                                int remaining = samples.size();
                                while (remaining > 0) {
                                    int n = Math.min(buffer.capacity() / 8, remaining);
                                    buffer.clear().limit(8 * n);
                                    while (buffer.hasRemaining())
                                        if (store.read(buffer) < 0)
                                            throw new EOFException("Truncated score transpose");
                                    buffer.flip();
                                    for (int i = 0; i < n; i++) {
                                        double s = buffer.getDouble();
                                        block.add(s, 0, 1 - s);
                                    }
                                    remaining -= n;
                                }
                            });
        } finally {
            Files.deleteIfExists(temp);
        }
        try (var sample = Files.newBufferedWriter(dir.resolve("data.sample"))) {
            sample.write("ID_1 ID_2\n0 0\n");
            for (String id : samples) sample.write(id + " " + id + "\n");
        }
        meta.put("samples", samples.size());
        meta.put("genes", genes.size());
        meta.put(
                "score_input",
                longFormat ? "DeepRVAT sample-major/gene-minor burdens" : "samples by genes");
        if (longFormat)
            meta.put(
                    "repeat_selection", average ? "float64 average of all stored repeats" : repeat);
        if (checkpoints)
            warnings.add(
                    "Input contains individual checkpoint columns. The original v1.0.0"
                        + " repeat-grouping workflow can produce different scores; use its repeat"
                        + " columns to reproduce that grouping.");
        warnings.add(
                "P154 writes the gene interval length as its pseudo-position and uses artificial"
                    + " A/C alleles. Interpret 2 × impairment as first-allele A dosage; C dosage is"
                    + " its complement.");
        return missing;
    }

    /**
     * Source rows are transposed in bounded tiles so full cohort x gene scores need not fit on
     * heap.
     */
    private static final class Transpose {
        final FileChannel channel;
        final List<String> samples;
        final int genes, capacity;
        final double[][] rows;
        final ByteBuffer out;
        int total, buffered;

        Transpose(FileChannel channel, List<String> samples, int genes) {
            this.channel = channel;
            this.samples = samples;
            this.genes = genes;
            capacity = Math.min(samples.size(), Math.max(1, 524288 / genes));
            rows = new double[capacity][];
            out = ByteBuffer.allocate(8 * capacity);
        }

        void accept(String id, double[] values) throws IOException {
            if (total >= samples.size() || !samples.get(total).equals(id))
                throw new IOException("Score sample order changed: " + id);
            rows[buffered++] = values;
            total++;
            if (buffered == capacity) flush();
        }

        void flush() throws IOException {
            if (buffered == 0) return;
            for (int g = 0; g < genes; g++) {
                out.clear();
                for (int r = 0; r < buffered; r++) out.putDouble(rows[r][g]);
                out.flip();
                channel.position(8 * ((long) g * samples.size() + total - buffered));
                while (out.hasRemaining()) channel.write(out);
            }
            Arrays.fill(rows, null);
            buffered = 0;
        }
    }

    private static boolean read(
            BufferedReader reader,
            List<BgenWriterInput.Gene> genes,
            boolean longFormat,
            int repeat,
            boolean average,
            boolean scores,
            Visit visit)
            throws IOException {
        String[] header = BgenWriterInput.fields(reader.readLine());
        if (!longFormat) {
            if (header.length != genes.size() + 1 || !header[0].equals("sample_id"))
                throw new IOException(
                        "Expected sample_id followed by ordered source gene IDs in score header");
            for (int g = 0; g < genes.size(); g++)
                if (!header[g + 1].equals(genes.get(g).key()))
                    throw new IOException("Score/gene order differs at " + genes.get(g).key());
            String line;
            while ((line = reader.readLine()) != null) {
                String[] v = BgenWriterInput.fields(line);
                if (v.length != header.length)
                    throw new IOException("Incorrect number of scores on sample row");
                double[] values = scores ? new double[genes.size()] : null;
                if (scores)
                    for (int j = 0; j < values.length; j++)
                        values[j] =
                                checked(BgenWriterInput.probability(v[j + 1]), v[0], header[j + 1]);
                visit.row(v[0], values);
            }
            return false;
        }
        int columns = header.length - 3;
        if (columns < 1
                || !header[0].equals("sample_id")
                || !header[1].equals("gene_id")
                || !header[header.length - 1].equals("mean"))
            throw new IOException(
                    "Use the existing DeepRVAT burdens.tsv with sample_id, gene_id, repeat_N or"
                        + " checkpoint_N, mean");
        boolean checkpoints = header[2].startsWith("checkpoint_");
        String prefix = checkpoints ? "checkpoint_" : "repeat_";
        for (int r = 0; r < columns; r++)
            if (!header[r + 2].equals(prefix + r))
                throw new IOException("Disordered DeepRVAT repeat columns");
        if (repeat < 0) repeat += columns;
        if (!average && (repeat < 0 || repeat >= columns))
            throw new IOException("Selected repeat missing in burdens table");
        String id = null, line;
        int nextGene = 0;
        double[] values = null;
        while ((line = reader.readLine()) != null) {
            String[] v = BgenWriterInput.fields(line);
            if (v.length != header.length) throw new IOException("Truncated DeepRVAT score row");
            if (nextGene == 0) {
                id = v[0];
                values = scores ? new double[genes.size()] : null;
            }
            String gene = genes.get(nextGene).key();
            if (!v[0].equals(id) || !v[1].equals(gene))
                throw new IOException(
                        "Expected sample-major gene order; missing or reordered "
                                + id
                                + " / "
                                + gene);
            if (scores) {
                double s = 0;
                if (average) {
                    for (int r = 0; r < columns; r++)
                        s += checked((float) BgenWriterInput.probability(v[r + 2]), id, gene);
                    s /= columns;
                } else s = checked((float) BgenWriterInput.probability(v[2 + repeat]), id, gene);
                values[nextGene] = s;
            }
            if (++nextGene == genes.size()) {
                visit.row(id, values);
                nextGene = 0;
            }
        }
        if (nextGene != 0) throw new IOException("Incomplete last sample in DeepRVAT burdens");
        return checkpoints;
    }

    private static double checked(double s, String sample, String gene) throws IOException {
        if (!Double.isFinite(s) || s < 0 || s > 1)
            throw new IOException(
                    "Invalid impairment score at "
                            + sample
                            + " / "
                            + gene
                            + ". Supply a finite probability in [0,1]. An absent score gives a"
                            + " partially missing original GP triplet");
        return s;
    }
}
