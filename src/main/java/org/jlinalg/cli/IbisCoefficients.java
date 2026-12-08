/* SPDX-License-Identifier: GPL-3.0-only */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.FollowupSupport.*;

/** Recalculates IBIS 1.20.9 seg2coef statistics from one or more chromosome outputs. */
final class IbisCoefficients {
    private IbisCoefficients() {}
    private static final float[] BOUNDARIES = {.475f,.176776695f,.088388348f,.044194174f,
            .022097087f,.011048543f,.005524272f,.002762136f};
    private static final String HEADER = "Individual1\tIndividual2\tKinship_Coefficient\tIBD2_Fraction\tSegment_Count\tDegree\n";
    private record Person(String family, String individual) {
        String label(boolean iidOnly) { return iidOnly ? individual : family + ":" + individual; }
    }
    private record Pair(int first, int second) {}
    private static final class Totals {
        long count;
        float one, two;
    }
    private static final class Cohort {
        final List<Person> people = new ArrayList<>();
        final Map<String,Integer> index = new HashMap<>();
        final Map<Pair,Totals> totals = new LinkedHashMap<>();
        final String idMode;
        Boolean iidOnly;
        Cohort(Path file, String idMode) throws IOException {
            this.idMode = idMode;
            if (!Set.of("auto", "iid", "family").contains(idMode))
                throw new IOException("--id-mode must be auto, iid or family");
            try (var reader = IbdSegments.reader(file)) {
                for (String line; (line = reader.readLine()) != null;) {
                    String[] f = line.strip().split("\\s+");
                    if (f.length != 6) throw new IOException("Expected six FAM fields at row " + (people.size()+1));
                    people.add(new Person(f[0], f[1]));
                }
            }
            if (people.isEmpty()) throw new IOException("Empty FAM file");
        }
        void identify(boolean requested) throws IOException {
            if (iidOnly != null) {
                if (iidOnly != requested) throw new IOException("Inconsistent IID/FID:IID naming across segment files");
                return;
            }
            iidOnly = requested;
            for (int i = 0; i < people.size(); i++) {
                String name = people.get(i).label(requested);
                if (index.putIfAbsent(name, i) != null) throw new IOException("Duplicate FAM identifier " + name);
            }
        }
        int find(String name) throws IOException {
            Integer result = index.get(name);
            if (result == null) throw new IOException("Segment ID is absent from the FAM file: " + name);
            return result;
        }
        void add(int first, int second, int type, float length) throws IOException {
            if (first < 0 || second >= people.size() || first >= second)
                throw new IOException("Expected two distinct FAM sample indices in ascending order");
            if (!Float.isFinite(length) || length < 0) throw new IOException("Invalid segment length in cM: " + length);
            if (type != 1 && type != 2) throw new IOException("Expected IBD1 or IBD2 segment type");
            Totals t = totals.computeIfAbsent(new Pair(first, second), k -> new Totals());
            t.count++;
            if (type == 1) t.one += length;
            else t.two += length;
            if (!Float.isFinite(t.one) || !Float.isFinite(t.two)) throw new IOException("IBD length sum overflow");
        }
    }

    private static void readText(BufferedInputStream input, Cohort cohort) throws IOException {
        var reader = new BufferedReader(new InputStreamReader(input, StandardCharsets.UTF_8));
        long lineNo = 0;
        for (String line; (line = reader.readLine()) != null;) {
            String[] f = line.strip().split("\\s+");
            lineNo++;
            if (lineNo == 1 && f.length == 12 && f[0].equals("iid1") && f[1].equals("iid2") && f[8].equals("length_cm")) continue;
            if (f.length != 12) throw new IOException("Expected 12 segment columns at line " + lineNo);
            boolean iid = switch (cohort.idMode) {
                case "iid" -> true;
                case "family" -> false;
                default -> !f[0].contains(":");
            };
            cohort.identify(iid);
            int type = switch (f[5]) { case "IBD1" -> 1; case "IBD2" -> 2; default -> 0; };
            cohort.add(cohort.find(f[0]), cohort.find(f[1]), type, Float.parseFloat(f[8]));
        }
    }

    private static void readBinary(BufferedInputStream input, Cohort cohort) throws IOException {
        DataInputStream in = new DataInputStream(input);
        in.readUnsignedByte();  // magic 129, already checked
        int n = Integer.reverseBytes(in.readInt());
        if (n < 2 || n > 16 * 1024 * 1024) throw new IOException("Invalid little-endian BSEG chromosome header length");
        byte[] names = new byte[n];
        in.readFully(names);
        int chroms = 0;
        for (byte b : names) if (b == 0) chroms++;
        if (names[n-1] != 0 || chroms == 0) throw new IOException("Invalid BSEG chromosome table");
        int naming = in.readUnsignedByte();
        if (naming > 1) throw new IOException("Invalid BSEG sample-name flag");
        if (!cohort.idMode.equals("auto") && cohort.idMode.equals("iid") != (naming == 1))
            throw new IOException("--id-mode differs from the BSEG header");
        cohort.identify(naming == 1);
        byte[] bytes = new byte[35];
        ByteBuffer row = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
        for (int first; (first = in.read()) != -1;) {
            bytes[0] = (byte)first;
            try { in.readFully(bytes, 1, bytes.length-1); }
            catch (EOFException e) { throw new IOException("Truncated BSEG record", e); }
            row.rewind();
            int a = row.getInt(), b = row.getInt(), chrom = Short.toUnsignedInt(row.getShort());
            if (chrom >= chroms) throw new IOException("BSEG chromosome index out of range");
            row.getInt(); row.getInt(); // Physical endpoints do not enter seg2coef.
            int type = Byte.toUnsignedInt(row.get());
            float start = row.getFloat(), end = row.getFloat();
            cohort.add(a, b, type, end - start);
        }
    }

    private static void read(Path path, Cohort cohort) throws IOException {
        try (var raw = new BufferedInputStream(Files.newInputStream(path))) {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            try (var input = new BufferedInputStream(gzip ? new GZIPInputStream(raw) : raw)) {
                input.mark(1);
                boolean binary = input.read() == 129;
                input.reset();
                if (binary) readBinary(input, cohort);
                else readText(input, cohort);
            }
        }
    }

    // Match C printf's default ties-to-even rounding on the promoted float.
    private static String sixDecimals(float value) {
        return new java.math.BigDecimal((double)value)
                .setScale(6, java.math.RoundingMode.HALF_EVEN).toPlainString();
    }

    static int degree(float phi) {
        if (phi < BOUNDARIES[7]) return -1;
        for (int i = 0; i < BOUNDARIES.length; i++) if (phi > BOUNDARIES[i]) return i;
        return BOUNDARIES.length;
    }

    static void write(Map<String,String> opts, Path out, Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        float length = Float.parseFloat(required(opts, "map-length-cm"));
        if (!Float.isFinite(length) || length <= 0) throw new IOException("--map-length-cm must be finite and positive");
        Path fam = Path.of(required(opts, "fam"));
        var hashes = new LinkedHashMap<String,String>();
        hashes.put(fam.toString(), hash(fam));
        var cohort = new Cohort(fam, opts.getOrDefault("id-mode","auto"));
        for (Path p : IbisCli.inputs(opts, "segments", "segment-list")) {
            hashes.put(p.toString(), hash(p));
            read(p, cohort);
        }
        List<Pair> pairs = new ArrayList<>(cohort.totals.keySet());
        pairs.sort(Comparator.comparingInt(Pair::first).thenComparingInt(Pair::second));
        long segments = 0;
        try (var writer = Files.newBufferedWriter(out.resolve("coefficients.tsv"))) {
            writer.write(HEADER);
            for (Pair pair : pairs) {
                Totals t = cohort.totals.get(pair);
                float phi = (float)((.25 * t.one + .5 * t.two) / length);
                phi += .001380f;
                segments += t.count;
                if (!Float.isFinite(phi) || !Float.isFinite(t.two / length))
                    throw new IOException("Kinship overflow. Verify the map length in cM");
                writer.write(String.join("\t", cohort.people.get(pair.first).label(cohort.iidOnly),
                        cohort.people.get(pair.second).label(cohort.iidOnly), sixDecimals(phi),
                        sixDecimals(t.two / length), Long.toString(t.count), Integer.toString(degree(phi))));
                writer.newLine();
            }
        }
        if (pairs.isEmpty()) warnings.add("No called segments. The coefficient table has zero observed pairs. Check the detector inputs and length thresholds.");
        manifest.put("input_sha256", hashes); manifest.put("map_length_cm", length); manifest.put("segments", segments);
        manifest.put("observed_pairs", pairs.size()); manifest.put("fam_samples", cohort.people.size());
    }
}
