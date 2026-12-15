/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedWriter;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.FileInputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Read fitted whole-genome cluster parameters from an Illumina EGT, in physical locus order. */
final class GentrainClusters {
    static final Set<String> OPTIONS = Set.of("egt", "out");
    static final String HELP = """
            gentrain clusters --egt FITTED.egt --out NEW
              Export per-marker fitted AA, AB and BB training counts, polar means and deviations,
              GenTrain scores, cluster separation and edit status to clusters.tsv.
              Supply an uncompressed Illumina WGT EGT version 3 with data block 1–4 or 6–9.
            """;
    static final String HEADER = "index\tmarker\taddress\tgentrain_score\toriginal_score\tcluster_separation"
            + "\tedited\tintensity_threshold\taa_n\taa_theta_mean\taa_theta_dev\taa_r_mean\taa_r_dev"
            + "\tab_n\tab_theta_mean\tab_theta_dev\tab_r_mean\tab_r_dev"
            + "\tbb_n\tbb_theta_mean\tbb_theta_dev\tbb_r_mean\tbb_r_dev";

    private GentrainClusters() {}

    private static final class Cursor implements AutoCloseable {
        final DataInputStream input;
        final long size;
        long position;

        Cursor(Path file, long offset) throws IOException {
            FileInputStream stream = new FileInputStream(file.toFile());
            try {
                size = stream.getChannel().size();
                if (offset < 0 || offset > size) throw new EOFException("EGT section extends past file end");
                stream.getChannel().position(offset);
                input = new DataInputStream(new BufferedInputStream(stream, 64 * 1024));
                position = offset;
            } catch (IOException e) {
                stream.close();
                throw e;
            }
        }

        int integer() throws IOException {
            int value = Integer.reverseBytes(input.readInt());
            position += 4;
            return value;
        }

        int octet() throws IOException {
            int value = input.readUnsignedByte();
            position++;
            return value;
        }

        float number() throws IOException { return Float.intBitsToFloat(integer()); }

        void skip(long bytes) throws IOException {
            if (bytes < 0 || bytes > size - position) throw new EOFException("Truncated EGT section");
            input.skipNBytes(bytes);
            position += bytes;
        }

        int stringLength() throws IOException {
            int length = 0;
            for (int shift = 0; shift <= 28; shift += 7) {
                int b = octet();
                if (shift == 28 && b > 7) throw new IOException("Invalid EGT string length");
                length |= (b & 127) << shift;
                if (b < 128) return length;
            }
            throw new IOException("Invalid EGT string length");
        }

        String text() throws IOException {
            int length = stringLength();
            if (length > size - position) throw new EOFException("Truncated EGT string");
            if (length > 4 * 1024 * 1024) throw new IOException("EGT text field exceeds 4 MiB");
            byte[] bytes = new byte[length];
            input.readFully(bytes);
            position += length;
            return StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(bytes)).toString();
        }

        void skipStrings(int count) throws IOException {
            for (int i = 0; i < count; i++) skip(stringLength());
        }

        @Override public void close() throws IOException { input.close(); }
    }

    private record Sections(int version, int loci, long parameters, long scores, long names,
                            long addresses, long counts) {}

    private static Sections locate(Path file, Map<String,Object> manifest) throws IOException {
        try (Cursor in = new Cursor(file, 0)) {
            int format = in.integer();
            if (format != 3) throw new IOException("Unsupported EGT file version " + format + "; supply WGT version 3");
            manifest.put("egt_file_version", format);
            for (String key : List.of("gencall_version", "cluster_version", "call_version",
                    "normalization_version", "date_created")) manifest.put(key, in.text());
            if (in.octet() != 1) throw new IOException("Requires an Illumina whole-genome (WGT) EGT");
            manifest.put("manifest_name", in.text());
            int version = in.integer();
            if (version < 1 || version == 5 || version > 9)
                throw new IOException("Unsupported EGT cluster data block " + version + "; supported versions are 1–4 and 6–9");
            manifest.put("egt_data_block_version", version);
            manifest.put("opa", in.text());
            int n = in.integer();
            if (n < 0) throw new IOException("Negative EGT locus count");
            long parameters = in.position;
            in.skip(n * (version < 5 ? 68L : 120L));
            long scores = in.position;
            in.skip(n * 13L);
            in.skipStrings(n); // Genotype descriptors precede the locus names.
            long names = in.position;
            in.skipStrings(n);
            long addresses = in.position;
            in.skip(n * 4L);
            long counts = in.position;
            in.skip(n * 12L);
            manifest.put("loci", n);
            manifest.put("trailing_bytes", in.size - in.position);
            return new Sections(version, n, parameters, scores, names, addresses, counts);
        } catch (EOFException e) {
            throw new IOException("Incomplete EGT header or section; restore the complete cluster file", e);
        }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        Path egt = Path.of(FollowupSupport.required(options, "egt"));
        if (Files.notExists(egt)) throw new NoSuchFileException(egt.toString());
        if (!Files.isRegularFile(egt)) throw new IOException("Supply an uncompressed regular EGT file: " + egt);
        Sections s = locate(egt, manifest);
        try (Cursor data = new Cursor(egt, s.parameters()); Cursor scores = new Cursor(egt, s.scores());
             Cursor names = new Cursor(egt, s.names()); Cursor addresses = new Cursor(egt, s.addresses());
             Cursor counts = new Cursor(egt, s.counts()); BufferedWriter out = Files.newBufferedWriter(dir.resolve("clusters.tsv"))) {
            out.write(HEADER);
            out.write('\n');
            int[] n = new int[3];
            float[][] polar = new float[4][3]; // R deviation, R mean, theta deviation, theta mean
            for (int i = 0; i < s.loci(); i++) {
                String name = names.text();
                if (name.isEmpty() || name.indexOf('\t') >= 0 || name.indexOf('\n') >= 0 || name.indexOf('\r') >= 0)
                    throw new IOException("Empty or invalid TSV marker name at EGT entry " + (i + 1));
                for (int j = 0; j < n.length; j++) {
                    n[j] = data.integer();
                    if (n[j] < 0) throw new IOException("Negative training count at marker " + name);
                    if (n[j] != counts.integer()) throw new IOException("Conflicting training counts at marker " + name);
                }
                for (float[] values : polar) {
                    for (int j = 0; j < values.length; j++) values[j] = data.number();
                }
                float threshold = 0;
                if (s.version() == 9) {
                    threshold = data.number();
                    data.skip(56);
                } else {
                    data.skip(s.version() < 5 ? 8 : 60);
                }
                float separation = scores.number();
                float total = scores.number();
                float original = scores.number();
                boolean edited = scores.octet() != 0;
                StringBuilder row = new StringBuilder(256);
                String field = name.indexOf('"') < 0 ? name : "\"" + name.replace("\"", "\"\"") + "\"";
                row.append(i + 1).append('\t').append(field).append('\t').append(addresses.integer())
                        .append('\t').append((double) total).append('\t').append((double) original).append('\t').append((double) separation)
                        .append('\t').append(edited).append('\t').append((double) threshold);
                for (int j = 0; j < n.length; j++) {
                    row.append('\t').append(n[j]).append('\t').append((double) polar[3][j]).append('\t').append((double) polar[2][j])
                            .append('\t').append((double) polar[1][j]).append('\t').append((double) polar[0][j]);
                }
                out.write(row.append('\n').toString());
            }
        } catch (EOFException e) {
            throw new IOException("Incomplete EGT model; restore the complete cluster file", e);
        }
        manifest.put("egt_sha256", FollowupSupport.hash(egt));
        if (s.version() != 9) warnings.add("Illumina BeadArrayFiles reports intensity_threshold as zero for this data-block version.");
    }
}
