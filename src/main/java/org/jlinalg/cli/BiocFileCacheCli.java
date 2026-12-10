/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.DriverManager;
import java.sql.SQLException;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Read core BiocFileCache resource fields and resolve local paths from the SQLite index. */
final class BiocFileCacheCli {
    private BiocFileCacheCli() {}

    static final String HELP = """
        biocfilecache list --cache DIR [--name EXACT_RESOURCE_NAME] --out NEW
        biocfilecache resolve --cache DIR (--rid BFC_ID | --rids FILE) --out NEW
        Open BiocFileCache.sqlite read-only. List returns core resource fields in database
        order. Resolve accepts exact resource IDs. Its text file has one ID per line, no header.
        Relative and web entries resolve against DIR. Local entries preserve their recorded path.
        resources.tsv includes the original location, resolved local path and its availability.
        Restore unavailable files with the original package or the recorded source.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        if (!Set.of("list","resolve").contains(op)) {
            err.println("FAIL2. Unknown biocfilecache operation '" + op + "'. Use biocfilecache --help.");
            return 2;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        if (tail.length == 1 && Set.of("help","-h","--help").contains(tail[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var flags = FollowupSupport.options(tail, op.equals("list")
                    ? Set.of("cache","name","out") : Set.of("cache","rid","rids","out"));
            return VariantScoreAnalysis.execute("biocfilecache", op, flags, out, err,
                    (work, manifest, warnings) -> inspect(op, flags, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". Use biocfilecache --help.");
            return 2;
        }
    }

    private static Set<String> selectedIds(Map<String,String> flags) throws IOException {
        if (flags.containsKey("rid") == flags.containsKey("rids"))
            throw new IOException("Choose one of --rid BFC_ID or --rids FILE");
        var ids = new LinkedHashSet<String>();
        if (flags.containsKey("rid")) {
            ids.add(FollowupSupport.required(flags,"rid"));
        } else {
            Path file = Path.of(FollowupSupport.required(flags,"rids"));
            try (BufferedReader reader = FollowupSupport.textReader(file)) {
                for (String line; (line = reader.readLine()) != null;) {
                    if (!line.isBlank()) ids.add(line);
                }
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply at least one cache resource ID");
        return ids;
    }

    private static void inspect(String op, Map<String,String> flags, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Path cache = Path.of(FollowupSupport.required(flags,"cache")).toAbsolutePath().normalize();
        Path db = cache.resolve("BiocFileCache.sqlite");
        Set<String> requested = op.equals("resolve") ? selectedIds(flags) : null;
        String name = flags.get("name");
        if (!Files.isRegularFile(db))
            throw new VariantScoreAnalysis.Unavailable("Missing cache database " + db + ". Supply an existing BiocFileCache directory.");
        try {
            Class.forName("org.sqlite.JDBC");
        } catch (ClassNotFoundException | LinkageError e) {
            throw new VariantScoreAnalysis.Unavailable("SQLite JDBC is unavailable. Use the packaged OmicsMatic executable with sqlite-jdbc.");
        }

        String sql = "SELECT rid, rname, rtype, fpath, rpath FROM resource";
        if (name != null) sql += " WHERE rname = ?";
        else if (requested != null && requested.size() == 1) sql += " WHERE rid = ?";
        sql += " ORDER BY id";
        Set<String> seen = new HashSet<>();
        int missingPaths = 0;
        Path output = work.resolve("resources.tsv");
        try (var con = DriverManager.getConnection("jdbc:sqlite:" + db.toUri().toASCIIString() + "?mode=ro");
             var statement = con.prepareStatement(sql);
             var rows = VariantScoreAnalysis.output(work, "resources.tsv", "rid","rname","rtype","fpath","rpath","local_exists")) {
            con.setAutoCommit(false);
            try (var metadata = con.createStatement();
                 var tables = metadata.executeQuery("SELECT name FROM sqlite_master WHERE type='table' AND name='metadata'")) {
                if (tables.next()) {
                    try (var values = con.createStatement();
                         var versions = values.executeQuery("SELECT key, value FROM metadata WHERE key IN ('package_version','schema_version')")) {
                        while (versions.next()) manifest.put("cache_" + versions.getString(1),versions.getString(2));
                    }
                }
            }
            if (name != null) statement.setString(1,name);
            else if (requested != null && requested.size() == 1) statement.setString(1,requested.iterator().next());
            try (var found = statement.executeQuery()) {
                while (found.next()) {
                    String rid = found.getString("rid");
                    if (requested != null && !requested.contains(rid)) continue;
                    if (rid == null || rid.isBlank() || !seen.add(rid))
                        throw new IOException("Missing or duplicate resource ID in the BiocFileCache resource table");
                    String type = found.getString("rtype");
                    String stored = found.getString("rpath");
                    if (stored == null || stored.isBlank() || type == null)
                        throw new IOException("Missing cache path or resource type for " + rid);
                    String resolved = switch (type) {
                        case "relative","web" -> cache.toString().replace(File.separatorChar,'/') + "/" + stored;
                        case "local" -> stored;
                        default -> throw new IOException("Unsupported cache resource type '" + type + "' for " + rid);
                    };
                    boolean exists = Files.exists(Path.of(resolved));
                    if (!exists) missingPaths++;
                    rows.printRecord(rid,found.getString("rname"),type,found.getString("fpath"),resolved,exists);
                }
            }
        } catch (SQLException e) {
            throw new IOException("Unable to read the BiocFileCache resource table in " + db + ". " + e.getMessage());
        }
        if (requested != null && !seen.containsAll(requested)) {
            var unknown = new LinkedHashSet<>(requested);
            unknown.removeAll(seen);
            throw new IOException("Unknown cache resource ID " + unknown.iterator().next() + ". Use biocfilecache list to find the recorded IDs.");
        }
        if (missingPaths > 0)
            warnings.add(missingPaths + " recorded local paths are unavailable. Check resources.tsv and restore the payload before using it.");
        manifest.put("cache_database",db.toString());
        manifest.put("cache_access","read-only");
        manifest.put("resource_count",seen.size());
        manifest.put("unavailable_paths",missingPaths);
        manifest.put("resource_table_sha256",FollowupSupport.hash(output));
    }
}
