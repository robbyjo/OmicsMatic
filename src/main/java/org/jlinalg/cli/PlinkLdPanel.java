/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import static java.nio.file.StandardOpenOption.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Quantized founder dosages in panel order. Keep a bounded prefix in RAM and spill the rest. */
final class PlinkLdPanel implements AutoCloseable {
    static final int SCALE = 16384;
    static final char MISSING = 65535;
    record Site(int index, String id, int chr, int bp, long sum, int called, int hardMissing) {
        boolean flip() { return sum > (long) called * SCALE; }
    }

    final List<Site> sites = new ArrayList<>();
    final Map<String,PlinkDosageReports.Marker> markers = new LinkedHashMap<>();
    final int samples;
    private final List<char[]> cache = new ArrayList<>();
    private final int capacity;
    private final Path scratch;
    private FileChannel spill;
    private ByteBuffer buffer;

    PlinkLdPanel(Path dir, int samples, long cacheBytes) throws IOException {
        if (samples < 2 || samples > Integer.MAX_VALUE / 2)
            throw new IOException("Select a panel with at least two founders and fewer than 2^30 samples");
        this.samples = samples;
        scratch = dir.resolve("dosages.tmp");
        capacity = (int) Math.min(Integer.MAX_VALUE, cacheBytes / (2L * samples + 32));
    }

    static PlinkLdPanel read(Map<String,String> options, Path input, Path sample, Path dir,
                             Map<String,Object> manifest, List<String> warnings) throws IOException {
        boolean vcf = options.containsKey("vcf");
        String field = required(options, vcf ? "dosage" : "ref-mode");
        var names = vcf ? PlinkDsVcf.samples(input, field) : List.<String>of();
        var ids = vcf ? List.<PlinkGlmInputs.Id>of() : PlinkDsBgen.samples(input, sample, field);
        if (sample != null) PlinkNativeScore.checkFounders(sample);
        int n = vcf ? names.size() : ids.size();
        var panel = new PlinkLdPanel(dir, n, Math.min(256L << 20, Runtime.getRuntime().maxMemory() / 4));
        try {
            boolean inferPhase = "haplotype".equals(options.get("ld-mode"));
            if (vcf) PlinkDsVcf.scan(input, field, names, false, panel::add, manifest, warnings, inferPhase);
            else PlinkDsBgen.scan(input, sample, field, ids, panel::add, manifest, warnings, inferPhase);
            manifest.put("samples", n);
            manifest.put("founders", "All samples assumed founders");
            manifest.put("autosomal_markers", panel.sites.size());
            manifest.put("dosage_spill_rows", panel.sites.size() - panel.cache.size());
            return panel;
        } catch (IOException | RuntimeException | Error e) {
            try { panel.close(); } catch (IOException ex) { e.addSuppressed(ex); }
            throw e;
        }
    }

    void add(String chr, String pos, String id, String ref, String alt, String ignored, double[] dosage)
            throws IOException {
        int bp = Integer.parseInt(pos);
        markers.put(id, new PlinkDosageReports.Marker(chr, Integer.toString(bp), ref, alt));
        long sum = 0;
        int called = 0, hardMissing = 0;
        char[] data = new char[samples];
        for (int i = 0; i < samples; ++i) {
            if (Double.isNaN(dosage[i])) {
                data[i] = MISSING;
                hardMissing++;
            } else {
                int q = (int) Math.round(dosage[i] * SCALE);
                data[i] = (char) q;
                sum += q;
                called++;
                int fraction = q % SCALE;
                if (Math.min(fraction, SCALE - fraction) > SCALE / 10) hardMissing++;
            }
        }
        sites.add(new Site(sites.size(), id, Integer.parseInt(chr), bp, sum, called, hardMissing));
        if (cache.size() < capacity) cache.add(data);
        else {
            if (spill == null) {
                spill = FileChannel.open(scratch, CREATE_NEW, READ, WRITE, DELETE_ON_CLOSE);
                buffer = ByteBuffer.allocate(2 * samples);
            }
            buffer.clear().asCharBuffer().put(data);
            while (buffer.hasRemaining()) spill.write(buffer);
        }
    }

    char[] row(int index) throws IOException {
        if (index < cache.size()) return cache.get(index);
        long offset = (long) (index - cache.size()) * buffer.capacity();
        buffer.clear();
        while (buffer.hasRemaining())
            if (spill.read(buffer, offset + buffer.position()) < 0) throw new IOException("Truncated dosage cache");
        char[] data = new char[samples];
        buffer.flip().asCharBuffer().get(data);
        return data;
    }

    @Override public void close() throws IOException {
        if (spill != null) spill.close();
    }
}
