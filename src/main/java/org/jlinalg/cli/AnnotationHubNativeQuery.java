/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.sql.*;
import java.time.LocalDate;
import java.util.*;
import java.util.regex.Pattern;

/** Offline full-catalog metadata selection for a released Bioconductor version. */
final class AnnotationHubNativeQuery {
    private AnnotationHubNativeQuery() {}

    private static final List<String> BASE = List.of("title","dataprovider","species","taxonomyid",
            "genome","description","coordinate_1_based","maintainer","rdatadateadded","preparerclass");
    private static final List<String> EXTRA = List.of("tags","rdataclass","rdatapath","sourceurl","sourcetype");
    private static final List<String> CHILD_TABLES = List.of("tags","rdatapaths","rdatapaths","input_sources","input_sources");
    private static final List<String> SUMMARY = List.of("id","title","dataprovider","species","genome","rdataclass","rdatadateadded","rdatapath");
    private record Resource(long rowid, String accession, Map<String,String> fields) {}

    static void run(Connection db, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String version = opts.getOrDefault("bioc-version","3.10");
        var requested = version(version);
        String release = opts.getOrDefault("release-date",version.equals("3.10") ? "2019-10-30" : null);
        if (release == null) throw new IOException("Supply the official --release-date for Bioconductor " + version);
        LocalDate cutoff = LocalDate.parse(release);
        if (version.equals("3.10") && !cutoff.equals(LocalDate.of(2019,10,30)))
            throw new IOException("Bioconductor 3.10 was released on 2019-10-30");
        LocalDate first, last;
        String dates = "SELECT min(d),max(d) FROM (SELECT rdatadateadded d FROM resources "
                + "UNION SELECT date(timestamp) d FROM timestamp) WHERE d <= ?";
        try (PreparedStatement st = db.prepareStatement(dates)) {
            st.setString(1,cutoff.toString());
            try (ResultSet rs = st.executeQuery()) {
                if (!rs.next() || rs.getString(1) == null)
                    throw new IOException("No catalog snapshot exists by the release date " + cutoff);
                first = LocalDate.parse(rs.getString(1));
                last = LocalDate.parse(rs.getString(2));
            }
        }
        LocalDate snapshot = LocalDate.parse(opts.getOrDefault("snapshot",last.toString()));
        if (snapshot.isBefore(first) || snapshot.isAfter(last))
            throw new IOException("Snapshot must be between " + first + " and " + last + " for release " + version);
        List<String> allVersions = new ArrayList<>();
        List<String> eligible = new ArrayList<>();
        try (var st = db.createStatement(); var rs = st.executeQuery("SELECT DISTINCT biocversion FROM biocversions")) {
            while (rs.next()) {
                String value = rs.getString(1);
                allVersions.add(value);
                if (version(value).compareTo(requested) <= 0) eligible.add(value);
            }
        }
        if (eligible.isEmpty() && !allVersions.isEmpty()) {
            eligible.addAll(allVersions);
            warnings.add("No catalog Bioconductor version precedes or equals " + version
                    + ". AnnotationHub 2.18.0 uses all stored versions for ordinary resources in this case.");
        }
        boolean ignoreCase = FollowupSupport.bool(opts,"ignore-case",true);
        String match = opts.getOrDefault("match","all");
        if (!Set.of("all","any").contains(match)) throw new IOException("--match must be all or any");
        if (opts.containsKey("patterns") && opts.containsKey("terms"))
            throw new IOException("Use a single --patterns file");
        String key = opts.containsKey("patterns") ? "patterns" : "terms";
        List<Pattern> patterns = new ArrayList<>();
        if (opts.containsKey(key)) {
            Path file = AnnotationHubNativeCli.input(opts,key);
            for (String expression : AnnotationHubNativeCli.lines(file)) patterns.add(regex(expression,ignoreCase));
            manifest.put("pattern_file_sha256",FollowupSupport.hash(file));
        }
        String slots = String.join(",", Collections.nCopies(eligible.size(),"?"));
        String joins = " FROM resources r JOIN rdatapaths p ON r.id=p.resource_id "
                + "JOIN biocversions b ON r.id=b.resource_id ";
        String where = "SELECT r.id" + joins + "WHERE p.rdataclass <> 'OrgDb' AND r.rdatadateadded <= ? "
                + "AND (r.rdatadateremoved IS NULL OR r.rdatadateremoved > ?) AND b.biocversion IN (" + slots + ") "
                + "UNION SELECT r.id" + joins + "WHERE p.rdataclass='OrgDb' AND b.biocversion=? "
                + "AND r.rdatadateremoved IS NULL";
        String sql = "SELECT id,ah_id," + String.join(",",BASE)
                + " FROM resources WHERE id IN (" + where + ") ORDER BY id";
        List<String> header = new ArrayList<>();
        header.add("id");
        header.addAll(BASE);
        header.addAll(EXTRA);
        long visible = 0, matched = 0;
        try (PreparedStatement st = db.prepareStatement(sql);
             var summary = VariantScoreAnalysis.output(dir,"resources.tsv",SUMMARY.toArray(String[]::new));
             var details = VariantScoreAnalysis.output(dir,"metadata.tsv",header.toArray(String[]::new))) {
            int i = 1;
            st.setString(i++,snapshot.toString());
            st.setString(i++,snapshot.toString());
            for (String value : eligible) st.setString(i++,value);
            st.setString(i,version);
            try (var rs = st.executeQuery()) {
                List<Resource> batch = new ArrayList<>(512);
                while (rs.next()) {
                    Map<String,String> fields = new LinkedHashMap<>();
                    for (String k : BASE) fields.put(k,rs.getString(k));
                    batch.add(new Resource(rs.getLong("id"),rs.getString("ah_id"),fields));
                    visible++;
                    if (batch.size() == 512) {
                        matched += emit(db,batch,patterns,match,opts,summary,details);
                        batch.clear();
                    }
                }
                matched += emit(db,batch,patterns,match,opts,summary,details);
            }
        }
        manifest.put("bioconductor_version",version);
        manifest.put("release_date",cutoff.toString());
        manifest.put("snapshot",snapshot.toString());
        manifest.put("visible_resources",visible);
        manifest.put("matched_resources",matched);
        if (matched == 0) warnings.add("No visible catalog resources matched the supplied metadata search.");
    }

    private static Runtime.Version version(String value) throws IOException {
        if (value == null || !value.matches("[1-9][0-9]*\\.(0|[1-9][0-9]*)"))
            throw new IOException("Invalid Bioconductor major.minor version: " + value);
        // Runtime.Version excludes trailing '.0', while Bioconductor uses it.
        return Runtime.Version.parse(value.endsWith(".0") ? value.substring(0,value.length()-2) : value);
    }

    private static Pattern regex(String expression, boolean ignoreCase) throws IOException {
        if (expression.contains("(?") || expression.contains("[[") || expression.contains("&&")
                || expression.matches(".*\\\\[A-Za-z0-9].*") || expression.matches(".*[?*+}][+?].*"))
            throw new IOException("Unsupported cross-engine regular expression " + expression
                    + ". Use portable literals, character ranges, grouping, alternation and ordinary repetitions");
        return Pattern.compile(expression,Pattern.DOTALL | (ignoreCase ? Pattern.CASE_INSENSITIVE | Pattern.UNICODE_CASE : 0));
    }

    private static long emit(Connection db, List<Resource> batch, List<Pattern> patterns, String match,
                             Map<String,String> opts, VariantScoreAnalysis.TableWriter summary,
                             VariantScoreAnalysis.TableWriter details) throws Exception {
        if (batch.isEmpty()) return 0;
        String ids = String.join(",",batch.stream().map(row -> Long.toString(row.rowid())).toList());
        for (int col = 0; col < EXTRA.size(); col++) {
            String field = EXTRA.get(col);
            String source = field.equals("tags") ? "tag" : field;
            Map<Long,List<String>> children = new HashMap<>();
            String sql = "SELECT DISTINCT " + source + ",resource_id FROM " + CHILD_TABLES.get(col)
                    + " WHERE resource_id IN (" + ids + ")";
            try (var st = db.createStatement(); var rs = st.executeQuery(sql)) {
                while (rs.next()) children.computeIfAbsent(rs.getLong(2), ignored -> new ArrayList<>())
                        .add(rs.getString(1));
            }
            for (Resource row : batch) {
                List<String> values = children.getOrDefault(row.rowid(),List.of());
                String collapsed = values.isEmpty() ? "NA" : String.join(", ",
                        values.stream().map(v -> Objects.toString(v,"NA")).toList());
                row.fields().put(field,field.equals("tags") ? rTags(values) : collapsed);
            }
        }
        long count = 0;
        for (Resource row : batch) {
            var fields = row.fields();
            if (!exact(opts,fields,"species") || !exact(opts,fields,"genome") || !exact(opts,fields,"rdataclass")) continue;
            List<String> rendered = fields.values().stream().map(v -> Objects.toString(v,"NA")).toList();
            String index = String.join("\r",rendered);
            if (!patterns.isEmpty()) {
                boolean ok = match.equals("all")
                        ? patterns.stream().allMatch(p -> p.matcher(index).find())
                        : patterns.stream().anyMatch(p -> p.matcher(index).find());
                if (!ok) continue;
            }
            List<String> shortRow = new ArrayList<>();
            shortRow.add(row.accession());
            for (String key : SUMMARY.subList(1,SUMMARY.size())) shortRow.add(Objects.toString(fields.get(key),"NA"));
            summary.printRecord(shortRow.toArray());
            List<String> output = new ArrayList<>();
            output.add(row.accession());
            output.addAll(rendered);
            details.printRecord(output.toArray());
            count++;
        }
        return count;
    }

    private static boolean exact(Map<String,String> opts, Map<String,String> fields, String key) {
        return !opts.containsKey(key) || Objects.equals(opts.get(key),fields.get(key));
    }

    private static String rTags(List<String> tags) {
        if (tags.isEmpty()) return "NULL";
        if (tags.size() == 1) return Objects.toString(tags.get(0),"NA");
        List<String> quoted = new ArrayList<>();
        for (String tag : tags) {
            quoted.add(tag == null ? "NA" : "\"" + tag.replace("\\","\\\\").replace("\"","\\\"")
                    .replace("\n","\\n").replace("\r","\\r").replace("\t","\\t") + "\"");
        }
        return "c(" + String.join(", ",quoted) + ")";
    }
}
