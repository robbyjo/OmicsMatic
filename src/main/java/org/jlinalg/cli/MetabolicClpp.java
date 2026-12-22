/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.stream.Stream;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R042. Read the published metabolic SuSiE and nested Open Targets Parquets directly. */
final class MetabolicClpp {
    private MetabolicClpp() {}

    static final String HELP = """
            coloc-clpp metabolic --metabolic NMR.parquet --sets IDS.tsv[.gz] --trait NAME
              --open-targets DIRECTORY [--only CS_ID,CS_ID] [--scope 25.09|subset] --out NEW
              Select an exact metabolic trait and eligible cs_id values. By default require all 25
              Open Targets 25.09 credible_set partitions. Declare --scope subset for an incomplete
              local directory or single file. Optional --study-index STUDY.parquet adds study labels.
              Compare ordered GRCh38 alleles for GWAS only. The strict cutoff is CLPP > 0.04.
              Check pairs.tsv, signals.tsv, contributions.tsv and WARNINGS.md for sensitivities.
              SKIP3 restore missing data or DuckDB. FAIL2 correct the inputs and choose a new directory.
              See docs/literature/metabolic-clpp.md for input formats and R042 discrepancies.
            """;
    private static final String PART = "part-%05d-6a6a5652-1853-4b3d-bced-0c0c0741606d-c000.snappy.parquet";
    private static final Pattern MEMBER = Pattern.compile("[^_\\s]+_[1-9][0-9]*_[^_\\s]+_[^_\\s]+");
    private static final Pattern COMPONENT = Pattern.compile("L([1-9]|10)");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 && Set.of("--help","-h").contains(args[0])) { out.print(HELP); return 0; }
        try {
            String[] flags = Arrays.stream(args).filter(a -> !a.equals("--no-config") && !a.equals("--no-log"))
                    .toArray(String[]::new);
            var options = FollowupSupport.options(flags,Set.of("metabolic","sets","trait","open-targets",
                    "scope","only","study-index","out"));
            return VariantScoreAnalysis.execute("coloc-clpp","metabolic",options,out,err,
                    (dir,manifest,warnings) -> analyze(options,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See coloc-clpp metabolic --help.");
            return 2;
        }
    }

    private static String label(String value,String field) throws IOException {
        if (value==null || value.isBlank() || !value.equals(value.strip()) || value.equals("NA")
                || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check " + field + " for missing or malformed identifiers");
        return value;
    }

    private static String variant(String id) throws IOException {
        if (id==null || !MEMBER.matcher(id).matches()) throw new IOException("Check chromosome_position_REF_ALT: " + id);
        return id;
    }

    private static BigDecimal probability(ResultSet r,int col) throws SQLException,IOException {
        double d = r.getDouble(col);
        if (r.wasNull() || !Double.isFinite(d) || d<0 || d>1)
            throw new IOException("Missing or invalid probability in " + r.getMetaData().getColumnLabel(col));
        return BigDecimal.valueOf(d);
    }

    private static boolean flag(ResultSet r,int col) throws SQLException,IOException {
        boolean value = r.getBoolean(col);
        if (r.wasNull()) throw new IOException("Missing Open Targets credible-set flag");
        return value;
    }

    private static String parquet(Pin source) throws IOException {
        String path = source.path().toString();
        for (char c : "*?[]".toCharArray()) if (path.indexOf(c)>=0)
            throw new IOException("Use literal paths without glob characters for Parquet files");
        return "read_parquet(" + GtexParquet.literal(path) + ")";
    }

    private static List<Path> files(Path path,boolean subset) throws IOException {
        if (subset && Files.isRegularFile(path)) return List.of(path);
        if (!Files.isDirectory(path))
            throw new VariantScoreAnalysis.Unavailable("Supply the Open Targets credible_set directory");
        List<Path> files;
        try (Stream<Path> paths = Files.list(path)) {
            files = paths.filter(f -> f.getFileName().toString().endsWith(".parquet")).sorted().toList();
        }
        if (files.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Restore the Parquet partitions");
        if (!subset) {
            List<Path> expected = new ArrayList<>();
            for (int i=0;i<25;i++) expected.add(path.resolve(String.format(Locale.ROOT,PART,i)));
            if (!expected.containsAll(files)) throw new IOException("Unexpected Parquet file in release directory");
            if (!expected.equals(files)) throw new VariantScoreAnalysis.Unavailable(
                    "Restore all 25 Open Targets 25.09 files. Use --scope subset only for a deliberate partial analysis");
        }
        return files;
    }

    private static Set<String> eligible(Pin list) throws IOException {
        Set<String> ids = new HashSet<>();
        try (var reader = FollowupSupport.textReader(list.path())) {
            if (!"cs_id".equals(reader.readLine())) throw new IOException("Expected a single cs_id column");
            String line;
            while ((line=reader.readLine())!=null)
                if (!ids.add(label(line,"cs_id"))) throw new IOException("Duplicate cs_id in --sets: " + line);
        }
        if (ids.isEmpty()) throw new IOException("Empty cs_id list");
        return ids;
    }

    private static void select(Connection db,ClppPanel panel,Pin file,Set<String> allowed,
                               String trait,String only) throws SQLException,IOException {
        Set<String> wanted = new LinkedHashSet<>();
        if (only!=null) for (String id : only.split(",",-1)) {
            if (!wanted.add(label(id,"--only")) || !allowed.contains(id))
                throw new IOException("Duplicate or ineligible --only identifier " + id);
        }
        String sql = "SELECT cs_id,variant,cs_index,pip,alpha1,alpha2,alpha3,alpha4,alpha5,"
                + "alpha6,alpha7,alpha8,alpha9,alpha10 FROM " + parquet(file) + " WHERE molecular_trait_id=?";
        try (PreparedStatement request = db.prepareStatement(sql)) {
            request.setString(1,trait);
            try (ResultSet r = request.executeQuery()) {
                while (r.next()) {
                    String id = label(r.getString(1),"cs_id");
                    if (!allowed.contains(id) || (only!=null && !wanted.contains(id))) continue;
                    var component = COMPONENT.matcher(label(r.getString(3),"cs_index"));
                    if (!component.matches() || !id.endsWith("_"+component.group())) throw new IOException("Expected a matching cs_index suffix L1 through L10 for " + id);
                    panel.add(id,variant(r.getString(2)),probability(r,4),probability(r,4+Integer.parseInt(component.group(1))));
                }
            }
        }
        if (panel.ids().isEmpty() || !panel.ids().containsAll(wanted))
            throw new IOException("No matching sets or missing --only ID. Verify the exact trait and eligible IDs");
        try (var st = db.createStatement()) {
            st.execute("CREATE TEMP TABLE selected (variant VARCHAR PRIMARY KEY)");
        }
        try (var insert = db.prepareStatement("INSERT INTO selected VALUES (?)")) {
            for (String id : panel.variants()) { insert.setString(1,id); insert.addBatch(); }
            insert.executeBatch();
        }
    }

    private static void compare(Connection db,ClppPanel panel,Pin file) throws SQLException,IOException {
        String sql = """
                SELECT studyId,studyLocusId,finemappingMethod,lead,v.variantId,
                       v.posteriorProbability,v.is95CredibleSet,v.is99CredibleSet
                FROM (SELECT studyId,studyLocusId,finemappingMethod,variantId AS lead,unnest(locus) AS v
                      FROM %s WHERE studyType='gwas') hits
                JOIN selected ON hits.v.variantId=selected.variant
                """.formatted(parquet(file));
        try (var st = db.createStatement(); ResultSet r = st.executeQuery(sql)) {
            while (r.next()) panel.join(label(r.getString(1),"studyId"),label(r.getString(2),"studyLocusId"),
                    label(r.getString(3),"finemappingMethod"),variant(r.getString(4)),variant(r.getString(5)),
                    probability(r,6),flag(r,7),flag(r,8));
        }
    }

    private static void annotate(Connection db,ClppPanel panel,Pin source,Path dir,List<String> warnings)
            throws IOException,SQLException {
        var seen = new HashSet<String>();
        String sql = "SELECT studyId,traitFromSource,pubmedId FROM " + parquet(source)
                + " WHERE studyType='gwas' ORDER BY studyId";
        try (var st = db.createStatement(); ResultSet r = st.executeQuery(sql);
             var writer = VariantScoreAnalysis.output(dir,"studies.tsv","study_id","trait_from_source","pmid")) {
            while (r.next()) {
                String id = r.getString(1);
                if (!panel.studies().contains(id)) continue;
                if (!seen.add(id)) throw new IOException("Repeated study ID in study index: " + id);
                writer.printRecord(id,Objects.toString(r.getString(2),"NA"),Objects.toString(r.getString(3),"NA"));
            }
        }
        int missing = panel.studies().size()-seen.size();
        if (missing>0) warnings.add("Missing " + missing + " study labels. Check index version and study IDs.");
    }

    private static void analyze(Map<String,String> options,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws Exception {
        String scope = options.getOrDefault("scope","25.09");
        if (!Set.of("25.09","subset").contains(scope)) throw new IOException("Expected --scope 25.09 or subset");
        boolean subset = scope.equals("subset");
        if (subset) warnings.add("PARTIAL Open Targets selection. Do not infer absence in the complete release.");
        String trait = label(FollowupSupport.required(options,"trait"),"trait");
        var panel = new ClppPanel(trait);
        Pin left = input(options,"metabolic"), sets = input(options,"sets");
        Pin index = options.containsKey("study-index") ? input(options,"study-index") : null;
        Path folder = Path.of(FollowupSupport.required(options,"open-targets")).toAbsolutePath().normalize();
        List<Path> locations = files(folder,subset);
        List<Pin> right = new ArrayList<>();
        for (Path file : locations) right.add(Pin.read(file));
        try {
            Class.forName("org.duckdb.DuckDBDriver");
        } catch (ClassNotFoundException | LinkageError ex) {
            throw new VariantScoreAnalysis.Unavailable("Use the executable JAR with DuckDB JDBC and native library");
        }
        try (var db = GtexParquet.open(); var st = db.createStatement()) {
            st.execute("SET threads=2");
            st.execute("SET memory_limit='2GB'");
            st.execute("SET temp_directory=" + GtexParquet.literal(dir.resolve("spill").toString()));
            select(db,panel,left,eligible(sets),trait,options.get("only"));
            for (Pin source : right) compare(db,panel,source);
            if (index!=null) annotate(db,panel,index,dir,warnings);
        } catch (LinkageError e) {
            throw new VariantScoreAnalysis.Unavailable("Check the DuckDB native library for this platform");
        }
        if (!locations.equals(files(folder,subset))) throw new IOException("Partition list changed during comparison");
        try (var pins = VariantScoreAnalysis.output(dir,"sources.tsv","role","file","bytes","sha256")) {
            report(pins,"metabolic",left);
            report(pins,"sets",sets);
            if (index!=null) report(pins,"study_index",index);
            for (Pin source : right) report(pins,"credible_set",source);
        }
        manifest.put("scope",scope);
        manifest.put("partitions",right.size());
        panel.write(dir,manifest,warnings);
    }

    private static void report(VariantScoreAnalysis.TableWriter out,String role,Pin source) throws IOException {
        source.check();
        out.printRecord(role,source.path().getFileName(),source.initial().size(),source.sha256());
    }
}
