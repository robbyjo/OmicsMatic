/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.regex.Pattern;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

record PlinkMetaInputs(String name, Pin pin) {
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[Ee][+-]?\\d+)?");

    static List<PlinkMetaInputs> read(Pin source) throws IOException {
        var inputs = new ArrayList<PlinkMetaInputs>();
        var names = new HashSet<String>();
        try (var table = AnalysisFileSupport.open(source.path(), "study", "file")) {
            for (var row : table) {
                String label = AnalysisFileSupport.field(row, "study");
                if (!label.matches("[A-Za-z0-9_.-]{1,128}") || !names.add(label))
                    throw new IOException("Use unique study labels with letters, digits, dot, dash or underscore. Check " + label);
                var file = source.path().resolveSibling(AnalysisFileSupport.field(row, "file")).normalize();
                Pin next = Pin.read(file);
                for (var previous : inputs)
                    if (Files.isSameFile(previous.pin.path(), file))
                        throw new IOException("Repeated study file for " + label + " and " + previous.name);
                inputs.add(new PlinkMetaInputs(label, next));
            }
        }
        if (inputs.size() < 2) throw new IOException("Supply at least two independent studies");
        return inputs;
    }

    private static double parse(String token) {
        if (!NUMBER.matcher(token).matches()) return Double.NaN;
        double x = Double.parseDouble(token);
        return Double.isFinite(x) ? x : Double.NaN;
    }

    private static String token(String value, String where) throws IOException {
        if (value.length() > 1024 || value.equals(".") || value.equals("0") || value.indexOf('\0') >= 0)
            throw new IOException("Supply a nonmissing marker ID and two allele labels of at most 1024 characters at " + where);
        return value;
    }

    long load(PlinkMetaSort sort, int index, String layout, String effect) throws IOException {
        String es = effect.equals("or") ? "OR" : "BETA";
        var required = layout.equals("p072")
                ? List.of("CHROMOSOME", "POSITION", "MARKERNAME", "EA", "NEA", es, "SE")
                : List.of("CHR", "BP", "SNP", "A1", "A2", es, "SE");
        long n = 0;
        try (var reader = FollowupSupport.textReader(pin.path())) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Missing header for " + name);
            var header = Arrays.asList(SPACE.split(line.strip()));
            if (new HashSet<>(header).size() != header.size() || !header.containsAll(required))
                throw new IOException("Check " + name + " for unique columns including " + required);
            int[] c = required.stream().mapToInt(header::indexOf).toArray();
            long number = 1;
            while ((line = reader.readLine()) != null) {
                number++;
                if (line.isBlank()) continue;
                String where = name + " line " + number;
                String[] x = SPACE.split(line.strip());
                if (x.length != header.size()) throw new IOException("Inconsistent field count at " + where);
                int chr = AnalysisFileSupport.positive(x[c[0]], "chromosome at " + where);
                int pos = AnalysisFileSupport.positive(x[c[1]], "position at " + where);
                if (chr > 22) throw new IOException("Use numeric autosomes 1 through 22 at " + where);
                String id = token(x[c[2]], where), a1 = token(x[c[3]], where), a2 = token(x[c[4]], where);
                if (a1.equals(a2)) throw new IOException("Supply distinct alleles at " + where);
                double b = parse(x[c[5]]);
                if (effect.equals("or")) b = b > 0 ? Math.log(b) : Double.NaN;
                sort.add(new PlinkMetaSort.Row(id, chr, pos, index, number, a1, a2, b, parse(x[c[6]])));
                n++;
            }
        }
        if (n == 0) throw new IOException("No study rows in " + name);
        pin.check();
        return n;
    }
}
