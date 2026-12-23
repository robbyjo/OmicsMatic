/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Review the ADC post-01a PSAM using the distinct 01b and 01c label rules. */
final class AdcPsamReview {
    private AdcPsamReview() { }

    private record Sample(String[] fields, String first, String last, boolean repeated) { }
    private static final Pattern SEPARATOR = Pattern.compile("[ \\t]+");

    static void run(Path input, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var samples = new ArrayList<Sample>();
        var original = new HashSet<String>();
        var firstNames = new HashSet<String>();
        var lastNames = new HashSet<String>();
        var collisions = new HashSet<String>();
        String[] header;
        int sex;
        int duplicates = 0;
        try (var reader = Files.newBufferedReader(input)) {
            header = fields(reader.readLine(), 1);
            var names = List.of(header);
            if (!header[0].equals("#IID") || names.contains("#FID") || names.contains("FID")
                    || names.contains("IID") || names.contains("X.IID"))
                throw new IOException("ADC 01b expects #IID without a family ID. Check the original post-01a PSAM. "
                        + "A #FID IID file cannot be converted by silently dropping family IDs");
            sex = names.indexOf("SEX");
            if (sex < 0 || new HashSet<>(names).size() != names.size()
                    || names.stream().skip(1).anyMatch(s -> s.startsWith("#")))
                throw new IOException("Supply a single #IID header containing SEX and unique column names");
            for (String line; (line = reader.readLine()) != null;) {
                int row = samples.size() + 2;
                String[] values = fields(line, row);
                if (values.length != header.length)
                    throw new IOException("Check the number of PSAM fields at line " + row);
                String id = values[0];
                if (!valid(id) || !original.add(id))
                    throw new IOException("Supply distinct nonmissing original #IID tokens. Check PSAM line " + row);
                String first = normalize01b(id);
                String last = id.substring(id.lastIndexOf('_') + 1);
                boolean repeated = !firstNames.add(first);
                if (repeated) duplicates++;
                if (!lastNames.add(last)) collisions.add(last);
                samples.add(new Sample(values, first, last, repeated));
            }
        }
        if (samples.isEmpty()) throw new IOException("Supply at least one post-01a sample below #IID");

        int inconsistent = 0, invalid = 0, collisionRows = 0, blankSex = 0;
        try (var review = VariantScoreAnalysis.output(dir, "review.tsv", "row", "original_iid", "sex",
                "iid_01b", "iid_01c", "duplicate_01b", "collision_01c", "status");
             var diagnostic = duplicates == 0 ? null : Files.newBufferedWriter(dir.resolve("script-01b.txt"))) {
            int row = 0;
            for (Sample s : samples) {
                var status = new ArrayList<String>();
                boolean collision = collisions.contains(s.last());
                if (s.repeated()) {
                    status.add("DUPLICATE_01B");
                    // fread treats literal NA as missing. 01b uses fwrite's empty missing field.
                    String value = s.fields()[sex];
                    if (value.equals("NA")) {
                        value = "";
                        blankSex++;
                    }
                    diagnostic.write(s.fields()[0] + " " + value + "\n");
                }
                if (collision) { collisionRows++; status.add("COLLISION_01C"); }
                if (!s.first().equals(s.last())) { inconsistent++; status.add("INCONSISTENT_IDS"); }
                if (!valid(s.first()) || !valid(s.last())) { invalid++; status.add("INVALID_NORMALIZED_ID"); }
                review.printRecord(++row, s.fields()[0], s.fields()[sex], s.first(), s.last(),
                        s.repeated(), collision, status.isEmpty() ? "OK" : String.join(",",status));
            }
        }

        warnings.add("Use only a supplied post-01a PSAM. Historical participant identities and exclusions are "
                + "unverified. Check review.tsv against authorized records. No sample was excluded.");
        warnings.add("Fields are preserved as text, including leading zeros. R fread may infer integers, missing "
                + "values or other types. Check numeric-looking identifiers and SEX before comparing files.");
        warnings.add("The source duplicate branch uses --make-bed but later requires .pgen, .pvar and .psam. "
                + "Check that all three files exist in the same format and sample order before proceeding.");
        if (duplicates > 0)
            warnings.add("WARNING. " + duplicates + " later occurrences of duplicate 01b labels. script-01b.txt is diagnostic only. "
                    + "It contains original IID SEX. PLINK expects FID IID here. Do not pass it to PLINK --remove.");
        if (blankSex > 0)
            warnings.add("WARNING. The script writes a blank SEX for NA in " + blankSex
                    + " duplicate rows. PLINK may interpret these as single IDs. Review the source PSAM.");
        if (collisionRows > 0)
            warnings.add("01c name collisions affect " + collisionRows + " samples. Review every matching row.");
        if (inconsistent > 0 || invalid > 0)
            warnings.add("01b and 01c disagree for " + inconsistent + " samples. Invalid normalized labels affect "
                    + invalid + " samples. Resolve ambiguous identities against the source roster.");
        boolean rename = duplicates == 0 && collisionRows == 0 && inconsistent == 0 && invalid == 0;
        manifest.put("psam_rows", samples.size());
        manifest.put("duplicates_01b", duplicates);
        manifest.put("missing_sex_01b", blankSex);
        manifest.put("collision_rows_01c", collisionRows);
        manifest.put("inconsistent_ids", inconsistent);
        manifest.put("invalid_normalized_ids", invalid);
        manifest.put("renamed_psam", rename);
        if (rename) writeRenamed(dir.resolve("renamed.psam"), header, sex, samples);
        else warnings.add("Withheld renamed.psam. Resolve all flagged rows and rerun in a new output directory.");
    }

    // 01b replaces the first [[:digit:]]*_ anywhere, then the first _.*.
    // Scan back from the first underscore to preserve any preceding nondigit prefix.
    private static String normalize01b(String id) {
        int underscore = id.indexOf('_');
        if (underscore < 0) return id;
        int start = underscore;
        while (start > 0 && Character.isDigit(id.codePointBefore(start)))
            start -= Character.charCount(id.codePointBefore(start));
        int end = id.indexOf('_', underscore + 1);
        return id.substring(0,start) + id.substring(underscore + 1, end < 0 ? id.length() : end);
    }

    private static boolean valid(String id) {
        return !id.isEmpty() && !id.startsWith("#") && !Set.of("0",".","NA").contains(id);
    }

    private static String[] fields(String line, int row) throws IOException {
        if (line == null || line.isBlank()) throw new IOException("Missing PSAM header or data at line " + row);
        String[] fields = SEPARATOR.split(line.strip());
        for (String field : fields)
            if (field.indexOf('"') >= 0 || field.codePoints().anyMatch(c -> Character.isISOControl(c)
                    || Character.isWhitespace(c) || Character.isSpaceChar(c)))
                throw new IOException("Use unquoted nonblank PSAM tokens. Check line " + row);
        return fields;
    }

    private static void writeRenamed(Path path, String[] header, int sex, List<Sample> samples) throws IOException {
        try (var out = Files.newBufferedWriter(path)) {
            out.write("#FID IID SEX");
            for (int i = 1; i < header.length; i++) if (i != sex) out.write(" " + header[i]);
            out.write('\n');
            for (Sample sample : samples) {
                String[] row = sample.fields();
                out.write("0 " + sample.last() + " " + row[sex]);
                for (int i = 1; i < row.length; i++) if (i != sex) out.write(" " + row[i]);
                out.write('\n');
            }
        }
    }
}
