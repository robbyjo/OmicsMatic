/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;

/** Project one chromosome from raw or BGZF BCF 2.2 into a temporary GT-only THORIN panel. */
final class ThorinBcfInput implements ShapeitBcf.Visitor {
    private final BufferedWriter output;
    private final String chromosome;
    private int previous;

    private ThorinBcfInput(BufferedWriter output, String chromosome) {
        this.output = output;
        this.chromosome = chromosome;
    }

    static void convert(Path bcf, Path vcf, String chromosome) throws IOException {
        var writer = Files.newBufferedWriter(vcf, StandardOpenOption.CREATE_NEW);
        try (writer) {
            var panel = new ThorinBcfInput(writer, chromosome);
            ShapeitBcf.read(bcf, ShapeitBcf.Limits.defaults(), panel, () -> { });
            if (panel.previous == 0)
                throw new IOException("No BCF records for chromosome " + chromosome + ". Check the exact contig name.");
        } catch (IOException | RuntimeException failure) {
            try { Files.deleteIfExists(vcf); }
            catch (IOException cleanup) { failure.addSuppressed(cleanup); }
            throw failure;
        }
    }

    @Override public void header(ShapeitBcf.HeaderView header) throws IOException {
        if (header.samples().isEmpty() || header.samples().stream().anyMatch(id -> !id.matches("[^\\s;=]+")))
            throw new IOException("Supply a BCF panel with valid sample names");
        output.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        output.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
        output.write(String.join("\t", header.samples()));
        output.write('\n');
    }

    @Override public void row(ShapeitBcf.Row row) throws IOException {
        if (!row.contig().equals(chromosome)) return;
        int position = row.position();
        if (position <= previous)
            throw new IOException("Sort BCF records and resolve duplicate positions at " + position);
        previous = position;
        if (row.alternates().size() != 1)
            throw new IOException("Provide biallelic BCF records at " + position);
        long expected = ThorinCli.Panel.referenceEnd(position, row.reference(), row.alternates().get(0));
        if (row.referenceLength() != row.reference().length())
            throw new IOException("Require a BCF reference length matching the REF span at " + position);
        var end = row.info().get("END");
        if (end != null && (end.width() != 1 || end.type() < 1 || end.type() > 3 || end.integers()[0] != expected))
            throw new IOException("Require a single integer INFO/END matching the REF span at " + position);
        if (row.formats().isEmpty() || !row.formats().get(0).name().equals("GT"))
            throw new IOException("Expected GT as first BCF FORMAT field at " + position);
        var gt = row.formats().get(0);
        if (gt.width() != 2) throw new IOException("Supply diploid BCF GT at " + position);
        int[] codes = gt.integers();
        var line = new StringBuilder().append(chromosome).append('\t').append(position).append('\t')
                .append(row.id()).append('\t').append(row.reference()).append('\t')
                .append(row.alternates().get(0)).append("\t.\t.\t.\tGT");
        for (int i = 0; i < codes.length; i += 2) {
            // Encoded 0/1 and negative sentinels are missing alleles or vector ends.
            int left = codes[i], right = codes[i + 1];
            if (left < 2 || left > 5 || right < 2 || right > 5)
                throw new IOException("Supply complete diploid BCF GT at " + position + " for sample " + (i / 2 + 1));
            int a = (left >>> 1) - 1, b = (right >>> 1) - 1;
            // Only the second allele's phase bit describes the separator in diploid GT.
            boolean phased = (right & 1) != 0;
            if (!phased && a != b)
                throw new IOException("Phase every BCF heterozygote at " + position + " for sample " + (i / 2 + 1));
            line.append('\t').append(a).append(phased ? '|' : '/').append(b);
        }
        output.write(line.append('\n').toString());
    }

}
