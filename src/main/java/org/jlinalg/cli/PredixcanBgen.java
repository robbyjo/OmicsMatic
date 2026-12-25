/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.pipeline.BgenVariantSource;

/** Stream layout-2 expected counts of the second stored allele in file sample order. */
final class PredixcanBgen {
    private PredixcanBgen() {}

    record Sample(String fid, String iid) {}

    @FunctionalInterface
    interface Sink {
        void accept(String id, String ref, String alt, double[] dosage) throws IOException;
    }

    private record Panel(BgenVariantSource source, List<Sample> samples) {}

    private static void identifier(String value, String field) throws IOException {
        if (value.isBlank() || value.equals(".") || value.codePoints().anyMatch(c ->
                Character.isWhitespace(c) || Character.isSpaceChar(c) || Character.isISOControl(c)
                || c == 0xfffd))
            throw new IOException("Missing or ambiguous " + field + " in PrediXcan BGEN input");
    }

    private static List<Sample> oxford(Path sample) throws IOException {
        List<Sample> people = new ArrayList<>();
        Set<Sample> seen = new HashSet<>();
        try (var reader = FollowupSupport.textReader(sample)) {
            String header = reader.readLine(), types = reader.readLine();
            if (header == null || types == null) throw new IOException("Missing Oxford sample headers");
            String[] names = header.strip().split("\\s+"), codes = types.strip().split("\\s+");
            if (names.length < 2 || names.length != codes.length || !names[0].equals("ID_1")
                    || !names[1].equals("ID_2") || !codes[0].equals("0") || !codes[1].equals("0"))
                throw new IOException("Expected Oxford ID_1 ID_2 columns and matching 0 0 type row");
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.strip().split("\\s+");
                if (row.length != names.length) throw new IOException("Ragged Oxford sample row");
                identifier(row[0], "Oxford FID");
                identifier(row[1], "Oxford IID");
                var person = new Sample(row[0], row[1]);
                if (!seen.add(person)) throw new IOException("Duplicate Oxford FID and IID pair");
                people.add(person);
            }
        }
        if (people.isEmpty()) throw new IOException("Empty Oxford sample file");
        return List.copyOf(people);
    }

    private static Panel panel(Path bgen, Path sample, boolean useRsid) throws IOException {
        // The generic reader prefers embedded IDs and otherwise accepts external keys.
        // Check which case applies explicitly so that an extra sample file is never ignored.
        boolean embedded;
        try (var index = new BgenixIndex(bgen);
             var file = new RandomAccessFile(bgen.toFile(), "r")) {
            if (index.layout != 2 || index.samples == 0 || index.variants == 0 || index.begin >= index.length)
                throw new IOException("Expected a nonempty layout-2 BGEN panel");
            file.seek(4);
            long headerSize = Integer.toUnsignedLong(Integer.reverseBytes(file.readInt()));
            file.seek(headerSize);
            embedded = Integer.reverseBytes(file.readInt()) < 0;
        }
        if (!embedded && sample == null)
            throw new IOException("No embedded BGEN sample identifiers. Supply --sample FILE.sample");
        List<Sample> people = sample == null ? null : oxford(sample);
        // A tab is excluded by the Oxford parser and keeps the two-part key unambiguous.
        List<String> keys = embedded ? null : people.stream().map(p -> p.fid() + "\t" + p.iid()).toList();
        BgenVariantSource source;
        try {
            source = useRsid ? BgenVariantSource.byRsid(bgen, keys) : new BgenVariantSource(bgen, keys);
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid BGEN sample axis. " + e.getMessage(), e);
        }
        if (embedded) {
            var axis = new ArrayList<Sample>();
            for (String id : source.metadata().sampleIds()) {
                identifier(id, "embedded sample ID");
                axis.add(new Sample(id, id));
            }
            if (people != null && !axis.equals(people))
                throw new IOException("Oxford FID/IID pairs disagree with embedded BGEN IDs or their order");
            people = List.copyOf(axis);
        }
        return new Panel(source, people);
    }

    static List<Sample> samples(Path bgen, Path sample) throws IOException {
        return panel(bgen, sample, false).samples();
    }

    private static String primaryId(RandomAccessFile file, long start) throws IOException {
        file.seek(start);
        byte[] text = new byte[Short.toUnsignedInt(Short.reverseBytes(file.readShort()))];
        file.readFully(text);
        return StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(text)).toString();
    }

    static void read(Path bgen, Path sample, boolean useRsid, Set<String> wanted, Sink sink)
            throws IOException {
        var panel = panel(bgen, sample, useRsid);
        Set<String> seen = new HashSet<>();
        // The generic reader can synthesize a display ID from an rsID or coordinates.
        // Check each selected key against the original header before scoring it.
        try (var input = panel.source().open();
             var frames = new BgenixIndex(bgen);
             var file = new RandomAccessFile(bgen.toFile(), "r")) {
            long offset = frames.begin;
            for (var block = input.read(1); block != null; block = input.read(1)) {
                var variant = block.variants().get(0);
                var frame = frames.at(offset);
                offset += frame.size();
                String id = variant.id();
                if (!wanted.contains(id)) continue;
                identifier(id, "variant key");
                String raw = useRsid ? frame.rsid() : primaryId(file, frame.start());
                if (!id.equals(raw))
                    throw new IOException("Missing or normalized BGEN variant ID. Check the selected key type");
                if (!seen.add(id)) throw new IOException("Duplicate selected BGEN variant key " + id);
                String first = frame.first(), second = frame.second();
                identifier(first, "first allele");
                identifier(second, "second allele");
                if (first.equalsIgnoreCase(second) || !first.equals(variant.referenceAllele())
                        || !second.equals(variant.alternateAllele()))
                    throw new IOException("Ambiguous stored BGEN allele order for " + id);
                double[] dosage = variant.dosages();
                byte[] ploidy = variant.genotypeMetadata().observedPloidies();
                for (int i = 0; i < dosage.length; i++) {
                    if (ploidy[i] != 2)
                        throw new IOException("PrediXcan requires diploid BGEN dosages for " + id);
                    if (!Double.isNaN(dosage[i]) && !(dosage[i] >= 0 && dosage[i] <= 2))
                        throw new IOException("Invalid BGEN allele dosage for " + id);
                }
                sink.accept(id, first, second, dosage);
            }
            if (offset != frames.length) throw new IOException("Trailing data after BGEN variants");
        }
    }
}
