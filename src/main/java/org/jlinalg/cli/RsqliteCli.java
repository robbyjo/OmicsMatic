/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

import java.sql.*;

/** Rebuild an R015 MODULE database from one region and network. */
final class RsqliteCli {
    private RsqliteCli() {}
    private static final String HELP = """
            rsqlite module --extra MODELS.tsv --weights COEFFICIENTS.tsv --out NEW
              Store one already selected coTWAS network in model.db. Requires Java SQLite JDBC.
              Supply the released extra and weights fields. Use NA for missing pred.perf.qval.
              Omit zeros and check nonzero counts. Do model training and selection upstream.
              SKIP3. Restore files or JDBC support. FAIL2. Check IDs, counts and numerics.
              Retry with new output. See docs/literature/rsqlite.md.
            """;
    private static final String[] EXTRA = {"gene","genename","gene_type","network","module",
            "alpha","lambda_min_mse","n_snps_in_window","n.snps.in.model",
            "pred.perf.R2","pred.perf.pval","pred.perf.qval"};
    private static final String[] WEIGHTS = {"gene","rsid","varID","ref_allele","eff_allele","weight","network"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("module")) throw new IllegalArgumentException("Choose module");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("extra","weights","out"));
            return VariantScoreAnalysis.execute("rsqlite","module",opts,out,err,(dir,m,w) -> {
                Pin extra = input(opts,"extra"), weights = input(opts,"weights");
                m.put("extra_sha256",extra.sha256());
                m.put("weights_sha256",weights.sha256());
                try {
                    Class.forName("org.sqlite.JDBC");
                    store(dir.resolve("model.db"),extra.path(),weights.path(),m,w);
                } catch (ClassNotFoundException | UnsatisfiedLinkError ex) {
                    throw new VariantScoreAnalysis.Unavailable("Provide SQLite JDBC for your platform and a writable temp directory");
                }
                extra.check();
                weights.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See rsqlite --help.");
            return 2;
        }
    }

    private static double probability(CSVRecord row, String key) throws IOException {
        double x = number(field(row,key),key);
        if (x < 0 || x > 1) throw new IOException("Expect [0,1] for " + key + " at row " + row.getRecordNumber());
        return x;
    }

    private static void store(Path db, Path extra, Path weights, Map<String,Object> m,
                              List<String> warnings) throws Exception {
        Map<String,Integer> remaining = new LinkedHashMap<>();
        String network = null;
        try (Connection c = DriverManager.getConnection("jdbc:sqlite:" + db);
             Statement s = c.createStatement()) {
            c.setAutoCommit(false);
            m.put("jdbc",c.getMetaData().getDriverVersion());
            s.execute("""
                    CREATE TABLE extra (gene TEXT, genename TEXT, gene_type TEXT, network TEXT, module TEXT,
                      alpha REAL, lambda_min_mse REAL, n_snps_in_window INTEGER, "n.snps.in.model" INTEGER,
                      "pred.perf.R2" REAL, "pred.perf.pval" REAL, "pred.perf.qval" INTEGER)
                    """);
            s.execute("""
                    CREATE TABLE weights (gene TEXT, rsid TEXT, varID TEXT, ref_allele TEXT,
                      eff_allele TEXT, weight REAL, network TEXT)
                    """);
            try (var rows = open(extra,EXTRA);
                 var add = c.prepareStatement("INSERT INTO extra VALUES (?,?,?,?,?,?,?,?,?,?,?,?)")) {
                for (var row : rows) {
                    String gene = field(row,"gene"), net = field(row,"network");
                    if (network == null) network = net;
                    if (!network.equals(net)) throw new IOException("Supply only one network per database");
                    for (int i=0; i<5; i++) add.setString(i+1,field(row,EXTRA[i]));
                    int window = positive(field(row,EXTRA[7]),EXTRA[7]);
                    int count = positive(field(row,EXTRA[8]),EXTRA[8]);
                    if (remaining.put(gene,count)!=null) throw new IOException("Duplicate summary for " + gene);
                    double lambda = number(field(row,EXTRA[6]),EXTRA[6]);
                    if (lambda < 0 || count > window) throw new IOException("Check penalty and SNP counts for " + gene);
                    add.setDouble(6,probability(row,EXTRA[5]));
                    add.setDouble(7,lambda);
                    add.setInt(8,window);
                    add.setInt(9,count);
                    add.setDouble(10,probability(row,EXTRA[9]));
                    add.setDouble(11,probability(row,EXTRA[10]));
                    if ("NA".equals(field(row,EXTRA[11]))) add.setNull(12,Types.INTEGER);
                    else add.setDouble(12,probability(row,EXTRA[11]));
                    add.executeUpdate();
                }
            }
            if (network == null) throw new IOException("Supply selected MODULE summaries");
            long zeros = 0, retained = 0;
            try (var rows = open(weights,WEIGHTS);
                 var add = c.prepareStatement("INSERT INTO weights VALUES (?,?,?,?,?,?,?)")) {
                for (var row : rows) {
                    String gene = field(row,"gene");
                    if (!remaining.containsKey(gene) || !network.equals(field(row,"network")))
                        throw new IOException("Unmatched gene or network at weight row " + row.getRecordNumber());
                    if (field(row,"ref_allele").equalsIgnoreCase(field(row,"eff_allele")))
                        throw new IOException("Alleles must differ at weight row " + row.getRecordNumber());
                    for (int i=0; i<5; i++) add.setString(i+1,field(row,WEIGHTS[i]));
                    double weight = number(field(row,"weight"),"weight");
                    if (weight == 0) { zeros++; continue; }
                    remaining.merge(gene,-1,Integer::sum);
                    add.setDouble(6,weight);
                    add.setString(7,network);
                    add.executeUpdate();
                    retained++;
                }
            }
            for (var item : remaining.entrySet())
                if (item.getValue()!=0) throw new IOException("Check n.snps.in.model against nonzero weights for " + item.getKey());
            try (var duplicates = s.executeQuery("SELECT gene,varID FROM weights GROUP BY gene,varID HAVING count(*)>1 LIMIT 1")) {
                if (duplicates.next()) throw new IOException("Duplicate nonzero varID for " + duplicates.getString(1));
            }
            s.execute("CREATE INDEX weights_rsid ON weights (rsid)");
            s.execute("CREATE INDEX weights_gene ON weights (gene)");
            s.execute("CREATE INDEX weights_rsid_gene ON weights (rsid, gene)");
            s.execute("CREATE INDEX gene_model_summary ON extra (gene)");
            c.commit();
            m.put("network",network);
            m.put("models",remaining.size());
            m.put("nonzero_weights",retained);
            m.put("zero_weights_omitted",zeros);
            if (zeros>0) warnings.add("Omitted " + zeros + " zero weights. Confirm the selected model counts.");
        }
    }
}
