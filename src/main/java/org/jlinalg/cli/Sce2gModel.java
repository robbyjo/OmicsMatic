/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Numeric representation of the two released scE2G 1.3 power-law classifiers. */
final class Sce2gModel {
    static final String COMMIT = "754ce2af985d201cf1a2e3e692aed09d233a16f1";

    enum Edition {
        MULTIOME(
                "multiome_powerlaw_v3",
                "2e865d640069dc07c5171566adad3f1991f194f2fcf059beee33c30dd547b59e",
                "e308575019abdf174a5a4b0dd89af5e0db69c0276c03188dd7fcb97407851725",
                1),
        ATAC(
                "scATAC_powerlaw_v3",
                "f12e90c802ec96e0370cb44cdc80e1ecadb568d0511074edae447dde7f76fcda",
                "5430e1623efec7905c9ea8db93765033ab2a73e7023aa68cfe94828d0284e3c4",
                0);
        final String id, modelHash, curveHash;
        final int tpm;

        Edition(String id, String modelHash, String curveHash, int tpm) {
            this.id = id;
            this.modelHash = modelHash;
            this.curveHash = curveHash;
            this.tpm = tpm;
        }
    }

    final Edition edition;
    final List<String> features;
    private final double intercept;
    private final double[] coefficients, quantiles, scores;

    private Sce2gModel(
            Edition ed, List<String> names, double a, double[] b, double[] q, double[] s) {
        edition = ed;
        features = List.copyOf(names);
        intercept = a;
        coefficients = b;
        quantiles = q;
        scores = s;
    }

    static Sce2gModel load(String setting, Map<Path, String> inputs) throws IOException {
        Edition ed =
                switch (setting) {
                    case "multiome", "multiome_powerlaw_v3" -> Edition.MULTIOME;
                    case "atac", "scATAC_powerlaw_v3" -> Edition.ATAC;
                    default -> null;
                };
        byte[] profile, curve;
        if (ed != null) {
            profile = embedded(ed, "model.json");
            curve = embedded(ed, "quantiles.tsv.gz");
        } else {
            Path dir = Path.of(setting).toAbsolutePath().normalize();
            profile = supplied(dir.resolve("model.json"), inputs);
            String hash = digest(profile);
            for (Edition possible : Edition.values())
                if (possible.modelHash.equals(hash)) ed = possible;
            if (ed == null)
                throw new IOException(
                        "Unrecognized scE2G numerical model. Restore a released export or use"
                            + " --model multiome or atac.");
            curve = supplied(dir.resolve("quantiles.tsv.gz"), inputs);
        }
        if (!digest(profile).equals(ed.modelHash) || !digest(curve).equals(ed.curveHash))
            throw new IOException(
                    "scE2G model and curve checksums must match the same release and modality.");
        Object obj = SimpleJson.parse(new String(profile, StandardCharsets.UTF_8));
        if (!(obj instanceof Map<?, ?> m)
                || !ed.id.equals(m.get("model"))
                || !COMMIT.equals(m.get("source_commit"))
                || !"1.3".equals(m.get("release"))
                || !(m.get("features") instanceof List<?> list)
                || list.size() != 6) throw new IOException("Invalid scE2G parameter schema.");
        List<String> names = new ArrayList<>();
        double[] coefficients = new double[list.size()];
        for (int i = 0; i < list.size(); i++) {
            if (!(list.get(i) instanceof Map<?, ?> f) || !(f.get("feature") instanceof String name))
                throw new IOException("Missing feature identity.");
            names.add(name);
            coefficients[i] = parameter(f.get("coefficient"));
        }
        double[] q = new double[10000], y = new double[10000];
        int n = 0;
        try (var reader =
                new BufferedReader(
                        new InputStreamReader(
                                new GZIPInputStream(new ByteArrayInputStream(curve)),
                                StandardCharsets.UTF_8))) {
            if (!"quantile\tscore".equals(reader.readLine()))
                throw new IOException("Invalid scE2G quantile header.");
            for (String line; (line = reader.readLine()) != null; ) {
                String[] fields = line.split("\t", -1);
                if (n >= q.length || fields.length != 2)
                    throw new IOException("Invalid scE2G quantile reference.");
                q[n] = Double.parseDouble(fields[0]);
                y[n] = Double.parseDouble(fields[1]);
                if (!Double.isFinite(q[n]) || !Double.isFinite(y[n]) || n > 0 && q[n] <= q[n - 1])
                    throw new IOException("Invalid or unordered quantile mapping.");
                n++;
            }
        }
        if (n != q.length) throw new IOException("Incomplete scE2G quantile reference.");
        return new Sce2gModel(ed, names, parameter(m.get("intercept")), coefficients, q, y);
    }

    private static double parameter(Object x) throws IOException {
        if (x instanceof Number n && Double.isFinite(n.doubleValue())) return n.doubleValue();
        throw new IOException("Nonfinite scE2G parameter.");
    }

    private static byte[] supplied(Path p, Map<Path, String> inputs) throws IOException {
        if (!Files.isRegularFile(p) || !Files.isReadable(p))
            throw new FileNotFoundException(
                    "Restore " + p + " or select a bundled --model multiome or atac.");
        if (Files.size(p) > 2_000_000) throw new IOException("Unexpected scE2G profile size.");
        byte[] data = Files.readAllBytes(p);
        inputs.put(p, digest(data));
        return data;
    }

    private static byte[] embedded(Edition ed, String name) throws IOException {
        String path = "/org/jlinalg/omics/sce2g/models/" + ed.id + "/" + name;
        try (var stream = Sce2gModel.class.getResourceAsStream(path)) {
            if (stream == null)
                throw new FileNotFoundException(
                        "Bundled resource missing: "
                                + path
                                + ". Install the complete scE2G-enabled JAR.");
            return stream.readAllBytes();
        }
    }

    static String digest(byte[] bytes) {
        try {
            return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes));
        } catch (NoSuchAlgorithmException e) {
            throw new AssertionError(e);
        }
    }

    double probability(double[] values, double epsilon) throws IOException {
        double dot = 0;
        for (int i = 0; i < coefficients.length; i++)
            dot += Math.log(Math.abs(values[i]) + epsilon) * coefficients[i];
        double linear = dot + intercept;
        if (!Double.isFinite(linear))
            throw new IOException(
                    "Nonfinite transformed model input or linear predictor. Verify feature units"
                        + " and --epsilon.");
        return 1 / (1 + Math.exp(-linear));
    }

    double interpolate(double q) {
        if (Double.isNaN(q)) return Double.NaN;
        int p = Arrays.binarySearch(quantiles, q);
        // scipy interp1d uses the segment to the left at an interior exact knot.
        int upper = p >= 0 ? p : -p - 1;
        upper = Math.min(quantiles.length - 1, Math.max(1, upper));
        int lower = upper - 1;
        double slope = (scores[upper] - scores[lower]) / (quantiles[upper] - quantiles[lower]);
        return Math.max(0, slope * (q - quantiles[lower]) + scores[lower]);
    }
}
