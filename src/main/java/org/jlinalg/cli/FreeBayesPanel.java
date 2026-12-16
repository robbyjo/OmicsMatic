/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.required;

/** Exact allele matching. Indexed panels load one genomic window at a time. */
final class FreeBayesPanel implements AutoCloseable {
    private final VCFFileReader reader;
    private final boolean indexed;
    private final Map<String, Map<Integer, List<VariantContext>>> records = new HashMap<>();
    private String contig;
    private int start, end;

    static Path input(Map<String,String> options, String key) throws Exception {
        Path file = Path.of(required(options, key));
        if (!Files.isRegularFile(file))
            throw new VariantScoreAnalysis.Unavailable("Supply a readable --" + key + " VCF at " + file);
        return file;
    }

    FreeBayesPanel(Path file) {
        reader = new VCFFileReader(file, false);
        indexed = reader.isQueryable();
        if (!indexed) {
            try (var it = reader.iterator()) {
                it.forEachRemaining(this::add);
            } catch (RuntimeException e) {
                reader.close();
                throw e;
            }
        }
    }

    void requireSample(String name) {
        if (!reader.getFileHeader().getGenotypeSamples().contains(name))
            throw new IllegalArgumentException("Panel sample absent: " + name + ". Supply a matching --panel-sample.");
    }

    private void add(VariantContext v) {
        records.computeIfAbsent(v.getContig(), k -> new HashMap<>())
                .computeIfAbsent(v.getStart(), k -> new ArrayList<>()).add(v);
    }

    VariantContext match(VariantContext call) {
        int pos = call.getStart();
        if (indexed && (!call.getContig().equals(contig) || pos < start || pos > end)) {
            records.clear();
            contig = call.getContig();
            start = pos;
            end = (int)Math.min(Integer.MAX_VALUE, (long)start + 65535);
            try (var it = reader.query(contig, start, end)) { it.forEachRemaining(this::add); }
        }
        var at = records.get(call.getContig());
        if (at == null) return null;
        VariantContext match = null;
        for (VariantContext v : at.getOrDefault(pos, List.of())) {
            if (!v.getAlleles().equals(call.getAlleles())) continue;
            if (match != null)
                throw new IllegalArgumentException("Ambiguous duplicate panel alleles at " + call.getContig() + ":" + pos);
            match = v;
        }
        return match;
    }

    @Override public void close() { reader.close(); }
}
