/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

/** CSI for a completed single-contig THORIN scaffold. */
final class ThorinCsi {
    private ThorinCsi() { }

    private static final ShapeitBcf.Limits RAW = ShapeitBcf.Limits.defaults();
    // Depth six has 299,593 possible bins plus the metadata bin. At most
    // one new chunk per record and two metadata pairs are needed.
    private static final GlimpseCsi.Limits LIMITS = new GlimpseCsi.Limits(
            RAW.inputBytes(), RAW.decodedBytes(), RAW.retainedBytes(), 1, 299594,
            Math.toIntExact(RAW.records() + 2), RAW.records(), 4 * RAW.headerCharacters(),
            RAW.retainedBytes() / 64);

    static void index(Path bcf, Path csi) throws IOException {
        // CREATE_NEW in the writer protects existing output, including the BCF itself.
        var writer = new GlimpseCsiWriter(csi, 1, LIMITS, () -> { });
        try (writer; var scanner = new Scanner(bcf, writer)) {
            var report = ShapeitBcf.read(bcf, RAW, scanner, () -> { });
            if (!report.complete() || !report.bgzf() || report.records() == 0)
                throw new IOException("THORIN requires a nonempty, complete BGZF scaffold BCF");
            scanner.wire.finish();
            writer.finish();
        } catch (IOException | RuntimeException failure) {
            try { Files.deleteIfExists(csi); }
            catch (IOException cleanup) { failure.addSuppressed(cleanup); }
            throw failure;
        }
    }

    private static final class Scanner implements ShapeitBcf.Visitor, AutoCloseable {
        private final Path source;
        private final GlimpseCsiWriter writer;
        private GlimpseBcfWire wire;

        Scanner(Path source, GlimpseCsiWriter writer) {
            this.source = source;
            this.writer = writer;
        }

        @Override public void header(ShapeitBcf.HeaderView header) throws IOException {
            if (header.contigs().size() != 1 || !header.contigs().containsKey(0) || header.samples().isEmpty())
                throw new IOException("THORIN requires one scaffold contig at RID 0 and target samples");
            wire = new GlimpseBcfWire(source, header, LIMITS, () -> { });
        }

        @Override public void row(ShapeitBcf.Row row) throws IOException {
            if (row.alternates().size() != 1 || row.formats().size() != 1 || row.format("GT") == null
                    || row.referenceLength() != row.reference().length())
                throw new IOException("THORIN requires biallelic GT scaffold records with exact REF spans");
            // Take both virtual offsets from the final BGZF stream, even for
            // records spanning blocks. The writer checks genomic and physical order.
            var frame = wire.frame(row, LIMITS.recordBytes());
            writer.record(0, row.position() - 1, row.referenceLength(), frame.start(), frame.end());
        }

        @Override public void close() throws IOException {
            if (wire != null) wire.close();
        }
    }
}
