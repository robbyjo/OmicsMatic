/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** An ordered local scalar log. State spacing and type inference follow Tracer's LogFileTraces. */
final class TracerChain {
    enum Type { REAL, INTEGER, CATEGORICAL }
    private static final Pattern DECIMAL = Pattern.compile(
            "-?(?:(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?[fFdD]?|[0-9]+[lL]|0x[0-9a-fA-F]+)");

    private static final class Column {
        Type type = Type.INTEGER;
        double[] values = new double[128];
        int size;
        final Map<String,Integer> categories = new LinkedHashMap<>();

        void append(String token) throws IOException {
            if (token.isBlank()) throw new IOException("Missing trace value");
            if (size == values.length) values = Arrays.copyOf(values, Math.multiplyExact(size, 2));
            if (type != Type.CATEGORICAL) {
                boolean special = token.equalsIgnoreCase("NaN") || token.equalsIgnoreCase("Infinity")
                        || token.equalsIgnoreCase("-Infinity");
                if (special || DECIMAL.matcher(token).matches()) {
                    try {
                        values[size++] = Double.parseDouble(token);
                    } catch (NumberFormatException bad) {
                        throw new IOException("Numeric token cannot be read by Tracer: " + token);
                    }
                    if (token.indexOf('.') >= 0 || special) type = Type.REAL;
                    return;
                }
                type = Type.CATEGORICAL;
                // Original changeTraceType re-encodes earlier numeric tokens using Double.toString.
                for (int i = 0; i < size; i++) values[i] = code(Double.toString(values[i]));
            }
            values[size++] = code(token);
        }

        int code(String label) {
            return categories.computeIfAbsent(label, ignored -> categories.size());
        }
    }

    private final LinkedHashMap<String,Column> columns;
    private final long[] keptStates;
    final Path path;
    final String sha256;
    final int discarded;
    final long burninStates;
    final long step;
    final int total;

    private TracerChain(Path path, String sha256, LinkedHashMap<String,Column> columns, long[] states,
                        int size, long burninStates, long step, int discarded) {
        this.path = path;
        this.sha256 = sha256;
        this.columns = columns;
        this.total = size;
        this.burninStates = burninStates;
        this.step = step;
        this.discarded = discarded;
        keptStates = Arrays.copyOfRange(states, discarded, size);
    }

    List<String> names() { return List.copyOf(columns.keySet()); }
    Type type(String parameter) { return column(parameter).type; }
    long[] sampleStates() { return keptStates.clone(); }
    int retained() { return keptStates.length; }
    double[] values(String parameter) {
        Column c = column(parameter);
        return Arrays.copyOfRange(c.values, discarded, c.size);
    }
    List<String> categoryLabels(String parameter) { return List.copyOf(column(parameter).categories.keySet()); }
    private Column column(String parameter) {
        var c = columns.get(parameter);
        if (c == null) throw new IllegalArgumentException("Unknown trace parameter: " + parameter);
        return c;
    }

    static Long burnin(Map<String,String> options) {
        if (!options.containsKey("burnin-states")) return null;
        long value = Long.parseLong(options.get("burnin-states"));
        if (value < 0) throw new IllegalArgumentException("--burnin-states must be nonnegative");
        return value;
    }

    static List<Path> inputs(Map<String,String> options) throws IOException {
        if (options.containsKey("log") == options.containsKey("logs"))
            throw new IllegalArgumentException("Specify exactly one of --log FILE or --logs FILE_LIST");
        if (options.containsKey("log")) return List.of(Path.of(options.get("log")).toAbsolutePath().normalize());
        Path manifest = Path.of(options.get("logs")).toAbsolutePath().normalize();
        List<Path> paths = new ArrayList<>();
        Set<Path> seen = new HashSet<>();
        for (String row : Files.readAllLines(manifest)) {
            if (row.isBlank()) continue;
            Path path = manifest.getParent().resolve(row.strip()).normalize();
            if (!seen.add(path.toRealPath())) throw new IOException("Repeated chain input: " + path);
            for (Path previous : paths) if (Files.isSameFile(previous, path))
                throw new IOException("Repeated chain file: " + path);
            paths.add(path);
        }
        if (paths.isEmpty()) throw new IOException("Empty chain list: " + manifest);
        return List.copyOf(paths);
    }

    static TracerChain read(Path source, Long requestedBurnin) throws IOException {
        Path path = source.toAbsolutePath().normalize();
        String before = FollowupSupport.hash(path);
        LinkedHashMap<String,Column> columns = new LinkedHashMap<>();
        long[] states = new long[128];
        int rows = 0;
        long step = -1;
        boolean afterBlank = false;
        try (InputStream bytes = Files.newInputStream(path);
             InputStream data = path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".gz")
                     ? new GZIPInputStream(bytes) : bytes;
             BufferedReader in = new BufferedReader(new InputStreamReader(data, StandardCharsets.UTF_8))) {
            int line = 0;
            String text;
            while ((text = in.readLine()) != null) {
                line++;
                // Tracer trims the whole line, while preserving whitespace inside tab-separated labels.
                String check = text.strip();
                if (check.isEmpty()) {
                    if (rows > 0) afterBlank = true;
                    continue;
                }
                if (columns.isEmpty() && (check.startsWith("#") || check.startsWith("["))) continue;
                if (afterBlank) throw new IOException("Data after a blank line at " + path + ":" + line);
                String[] fields = check.split("\t", -1);
                // BEAST Logger appends a tab to some valid headers/rows.
                int count = fields.length;
                while (count > 0 && fields[count-1].isEmpty()) count--;
                if (columns.isEmpty()) {
                    if (count < 2) throw new IOException("Expected a tab-separated state column and at least one trace");
                    for (int i = 1; i < count; i++) {
                        String name = fields[i];
                        if (name.isEmpty() || columns.putIfAbsent(name, new Column()) != null)
                            throw new IOException("Empty or duplicate trace column: " + name);
                    }
                    continue;
                }
                if (count != columns.size()+1) throw new IOException("Wrong trace row width at " + path + ":" + line);
                long state;
                try {
                    state = new BigDecimal(fields[0].strip()).longValueExact();
                } catch (NumberFormatException | ArithmeticException e) {
                    throw new IOException("Expected an integral state at " + path + ":" + line);
                }
                if (state < 0) throw new IOException("Negative state at " + path + ":" + line);
                if (rows == 0 && state == 1) state = 0; // MrBayes convention used by Tracer
                if (rows >= 1 && state <= states[rows-1]) throw new IOException("Non-increasing state at line " + line);
                if (rows == 2) step = state-states[1];
                if (rows >= 3 && state-states[rows-1] != step)
                    throw new IOException("Inconsistent trace spacing at " + path + ":" + line);
                if (rows == states.length) states = Arrays.copyOf(states, Math.multiplyExact(rows, 2));
                states[rows++] = state;
                int i = 1;
                for (Column c : columns.values()) c.append(fields[i++]);
            }
        }
        if (rows == 0) throw new IOException("No sampled states in " + path);
        if (step < 0) step = states[rows-1]; // upstream fallback for two or fewer records
        long burn = requestedBurnin == null ? states[rows-1]/10 : requestedBurnin;
        if (burn < 0) throw new IOException("Burn-in must be nonnegative");
        if (step == 0 && burn != 0) throw new IOException("Cannot apply burn-in to a single state at zero");
        long skip = step == 0 ? 0 : burn/step;
        if (skip >= rows) throw new IOException("Burn-in discards every sample in " + path);
        if (!before.equals(FollowupSupport.hash(path))) throw new IOException("Trace changed while reading: " + path);
        return new TracerChain(path, before, columns, states, rows, burn, step, (int)skip);
    }
}
