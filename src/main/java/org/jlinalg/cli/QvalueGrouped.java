/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.QvalueNative.bool;
import static org.jlinalg.cli.QvalueNative.num;

/** One independent Storey fit per tuple of grouping fields. */
final class QvalueGrouped {
    static final String HELP = """
            qvalue grouped --input FILE.tsv[.gz] --group-columns NAME[,NAME...] --out NEW
              [--mode estimate|pi0|lfdr|truncp] [--p-column p] [--id-column NAME]
              [--contiguous false] [--on-error fail|report|r002] [--comparison le|lt]
              [--min-rows 1] [--replace-zero false]
              Supply complete families. Each uses the same native settings independently.
              Interleaved families are allowed. For large inputs use --contiguous true with each
              family in one block. A repeated block fails the run. Inspect families.tsv for pi0,
              pi1, counts, failed fits and selection boundaries. rows.tsv keeps the input order.
              With report, failed estimates are NA. Only r002 applies the study fallback to
              bootstrap pi1 on estimation failure. --replace-zero true fits zeros as MIN_NORMAL.
            """;
    private static final List<String> METRICS = List.of("rows","n","pi0","pi1","mean_pi0_lambda",
            "max_p","discoveries","largest_passing_p","status","diagnostic");
    private static final Set<String> DENSITY = Set.of("transf","adj","eps","trunc","monotone","density-coordinates");
    private static final Set<String> ESTIMATION = Set.of("lambda","pi0-method","smooth-df","smooth-log");

    private QvalueGrouped() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var allowed = new HashSet<>(QvalueNative.OPTIONS);
        allowed.addAll(List.of("mode","group-columns","contiguous","on-error","comparison","min-rows","replace-zero"));
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("qvalue", "grouped", opts, out, err,
                    (dir, manifest, warnings) -> new Batch(opts).process(dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See qvalue grouped --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> o, String key, String first, String... more) throws IOException {
        String value = o.getOrDefault(key,first);
        if (!first.equals(value) && !List.of(more).contains(value))
            throw new IOException("Invalid --" + key + ". See qvalue grouped --help");
        return value;
    }

    private static void reject(Map<String,String> o, Collection<String> keys, String reason) throws IOException {
        for (String key : keys) if (o.containsKey(key)) throw new IOException("--" + key + " " + reason);
    }

    private static final class Family {
        final int number;
        final List<String> key;
        final List<String> ids;
        int size, observed, next;
        double[] values = new double[16];
        double max = Double.NaN;
        QvalueNative.Estimates fit;

        Family(int number, List<String> key, boolean keepIds) {
            this.number = number;
            this.key = key;
            ids = keepIds ? new ArrayList<>() : null;
        }

        void add(double p, String id) {
            if (size == values.length) values = Arrays.copyOf(values, size + size/2);
            values[size++] = p;
            if (!Double.isNaN(p)) {
                if (observed++ == 0 || p > max) max = p;
            }
            if (ids != null) ids.add(id);
        }
    }

    private static final class Batch {
        final Map<String,String> opts;
        final List<String> columns;
        final String pColumn, idColumn, mode, policy;
        final boolean q, density, contiguous, strict, replaceZero;
        final double level;
        final int minRows;
        long rowCount, observed, undefinedQ, replaced;
        int failed, fallback, skipped;

        Batch(Map<String,String> opts) throws IOException {
            this.opts = opts;
            columns = Arrays.stream(FollowupSupport.required(opts,"group-columns").split(",",-1))
                    .map(String::strip).toList();
            pColumn = opts.getOrDefault("p-column","p");
            idColumn = opts.get("id-column");
            if (columns.stream().anyMatch(String::isEmpty) || columns.contains(pColumn)
                    || new HashSet<>(columns).size() != columns.size())
                throw new IOException("Specify unique nonempty grouping columns distinct from the P column");
            mode = choice(opts,"mode","estimate","pi0","lfdr","truncp");
            policy = choice(opts,"on-error","fail","report","r002");
            minRows = PhmTables.positive(opts.getOrDefault("min-rows","1"),"min-rows");
            contiguous = bool(opts,"contiguous",false);
            replaceZero = bool(opts,"replace-zero",false);
            q = mode.equals("estimate") || mode.equals("truncp");
            density = q ? bool(opts,"lfdr-out",true) : mode.equals("lfdr");
            strict = choice(opts,"comparison","le","lt").equals("lt");
            level = num(opts,"fdr-level",Double.NaN);
            validate();
        }

        // Invalid global settings must never become per-family failures or fallback estimates.
        void validate() throws IOException {
            if (!q) reject(opts, List.of("pfdr","lfdr-out","fdr-level","comparison"), "requires an estimate or truncp fit");
            bool(opts,"pfdr",false);
            if (opts.containsKey("comparison") && Double.isNaN(level)) throw new IOException("--comparison requires --fdr-level");
            if (!Double.isNaN(level) && !(level > 0 && level <= 1)) throw new IOException("Use --fdr-level in (0,1]");
            if (policy.equals("r002") && !(mode.equals("pi0") && "bootstrap".equals(opts.get("pi0-method"))))
                throw new IOException("--on-error r002 requires --mode pi0 --pi0-method bootstrap");
            if (opts.containsKey("pi0")) {
                reject(opts,ESTIMATION,"cannot be combined with a supplied pi0");
                double pi = num(opts,"pi0",1);
                if (!(pi > 0 && pi <= 1)) throw new IOException("Use --pi0 in (0,1]");
            } else {
                double[] grid = QvalueNative.lambdaGrid(opts);
                for (int j=1;j<grid.length;j++) if (grid[j] == grid[j-1])
                    throw new IOException("Supply distinct lambda values");
                if (grid.length == 1 || "bootstrap".equals(opts.get("pi0-method"))) {
                    reject(opts,List.of("smooth-df","smooth-log"),"requires multi-lambda smoothing");
                } else {
                    double df = num(opts,"smooth-df",3);
                    if (!(df > 1 && df <= grid.length)) throw new IOException("Check --smooth-df and the lambda grid");
                    bool(opts,"smooth-log",false);
                }
            }
            if (!density) reject(opts,DENSITY,"requires a local FDR fit");
            else {
                double eps = num(opts,"eps",1e-8);
                if (!(eps > 0 && eps < .5 && 1-eps < 1 && num(opts,"adj",1.5) > 0))
                    throw new IOException("Use 0 < eps < .5 (representable away from 1) and positive adj");
                choice(opts,"transf","probit","logit");
                choice(opts,"density-coordinates","current","pre-4.4");
                bool(opts,"monotone",true);
                bool(opts,"trunc",true);
            }
        }

        String[] header() {
            var h = new ArrayList<>(List.of("family"));
            for (String column : columns) {
                String key = column;
                while (h.contains(key) || METRICS.contains(key)) key = "group." + key;
                h.add(key);
            }
            h.addAll(METRICS);
            return h.toArray(String[]::new);
        }

        boolean passes(double value) { return strict ? value < level : value <= level; }

        void fit(Family f, VariantScoreAnalysis.TableWriter summary, VariantScoreAnalysis.TableWriter grid)
                throws IOException {
            String status = "OK", reason = "";
            double pi = Double.NaN, pi1 = Double.NaN, mean = Double.NaN, boundary = Double.NaN;
            int calls = 0;
            if (f.size < minRows) {
                skipped++;
                status = "BELOW_MIN_ROWS";
                reason = "Fewer than " + minRows + " input rows before dropping missing P values";
            } else {
                double[] p = Arrays.copyOf(f.values,f.size);
                if (replaceZero) for (int i=0;i<p.length;i++) if (p[i] == 0) {
                    p[i] = Double.MIN_NORMAL;
                    replaced++;
                }
                try {
                    if (mode.equals("truncp") && f.max == 0 && !replaceZero)
                        throw new IOException("Cannot rescale a family with maximum P of zero");
                    if (mode.equals("truncp")) p = QvalueEmpirical.rescaleTruncated(p);
                    f.fit = QvalueNative.analyze(p,opts,q,density);
                } catch (IOException ex) {
                    reason = ex.getMessage();
                    if (policy.equals("fail"))
                        throw new IOException("Family " + f.number + " " + f.key + " failed. " + reason,ex);
                    if (policy.equals("r002")) {
                        status = "FALLBACK_PI1_ONE";
                        fallback++;
                        pi1 = 1;
                    } else {
                        status = "FAILED";
                        failed++;
                    }
                }
            }
            boolean tested = f.fit != null && q && Double.isFinite(level);
            if (f.fit != null) {
                pi = f.fit.pi0();
                pi1 = 1-pi;
                mean = Arrays.stream(f.fit.pi0Lambda()).average().orElse(Double.NaN);
                for (int j=0;j<f.fit.lambda().length;j++)
                    grid.printRecord(f.number,f.fit.lambda()[j],f.fit.pi0Lambda()[j],
                            f.fit.pi0Smooth().length == 0 ? "NA" : f.fit.pi0Smooth()[j]);
                if (tested) for (int i=0;i<f.size;i++) {
                    if (passes(f.fit.qvalues()[i])) {
                        if (calls++ == 0 || f.values[i] > boundary) boundary = f.values[i];
                    }
                }
            }
            var line = new ArrayList<Object>();
            line.add(f.number);
            line.addAll(f.key);
            Collections.addAll(line,f.size,f.observed,number(pi),number(pi1),number(mean),number(f.max),
                    tested ? calls : "NA",number(boundary),status,reason);
            summary.printRecord(line.toArray());
        }

        void emit(Family f, VariantScoreAnalysis.TableWriter rows) throws IOException {
            int i = f.next++;
            double p = f.values[i];
            boolean hasQ = f.fit != null && q && Double.isFinite(p);
            double adj = hasQ ? f.fit.qvalues()[i] : Double.NaN;
            if (hasQ && Double.isNaN(adj)) undefinedQ++;
            long row = ++rowCount;
            rows.printRecord(row,f.ids == null ? row : f.ids.get(i),f.number,number(p),hasQ ? adj : "NA",
                    f.fit != null && density ? number(f.fit.lfdr()[i]) : "NA",
                    Double.isFinite(level) && Double.isFinite(adj) ? (passes(adj) ? "TRUE" : "FALSE") : "NA");
        }

        static Object number(double n) { return Double.isNaN(n) ? "NA" : n; }

        static double readP(String raw, long row) throws IOException {
            String value = raw.strip();
            if (value.isEmpty() || value.equals("NA") || value.equals("NaN") || value.equals(".")) return Double.NaN;
            double p = PhmTables.number(value,"P at row " + row);
            if (p<0 || p>1) throw new IOException("P outside [0,1] at row " + row);
            return p;
        }

        void process(Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
            var source = PhmTables.input(opts,"input");
            var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false)
                    .setHeader().setSkipHeaderRecord(true).get();
            var keys = new LinkedHashMap<List<String>,Family>();
            // In contiguous mode keep only the keys and the current family's data.
            var order = new ArrayList<Family>();
            try (var reader = FollowupSupport.textReader(source.path());
                 var table = format.parse(reader);
                 var summary = VariantScoreAnalysis.output(out,"families.tsv",header());
                 var grid = VariantScoreAnalysis.output(out,"lambda.tsv","family","lambda","pi0_lambda","pi0_smooth");
                 var rows = VariantScoreAnalysis.output(out,"rows.tsv","row","id","family","p","qvalue","lfdr","significant")) {
                var h = table.getHeaderNames();
                if (h.stream().anyMatch(String::isBlank) || new HashSet<>(h).size() != h.size()
                        || !h.containsAll(columns) || !h.contains(pColumn) || (idColumn != null && !h.contains(idColumn)))
                    throw new IOException("Check for unique headers and all requested group, P and ID columns");
                Family block = null;
                for (CSVRecord r : table) {
                    var key = new ArrayList<String>(columns.size());
                    for (String column : columns) {
                        String value = PhmTables.field(r,column);
                        if (value.equals("NA") || value.equals("NaN") || value.equals(".") || !value.equals(value.strip()))
                            throw new IOException("Missing or padded " + column + " at row " + r.getRecordNumber());
                        key.add(value);
                    }
                    double p = readP(r.get(pColumn),r.getRecordNumber());
                    if (Double.isFinite(p)) observed++;
                    if (contiguous) {
                        if (block == null || !block.key.equals(key)) {
                            if (keys.containsKey(key)) throw new IOException("Repeated family block at row "
                                    + r.getRecordNumber() + ". Group rows together or omit --contiguous true");
                            if (block != null) {
                                fit(block,summary,grid);
                                while (block.next < block.size) emit(block,rows);
                            }
                            block = new Family(keys.size()+1,key,idColumn != null);
                            keys.put(key,null);
                        }
                    } else {
                        block = keys.computeIfAbsent(key,k -> new Family(keys.size()+1,k,idColumn != null));
                        order.add(block);
                    }
                    block.add(p,idColumn == null ? null : r.get(idColumn));
                }
                if (block == null) throw new IOException("No test rows in the input table");
                if (contiguous) {
                    fit(block,summary,grid);
                    while (block.next < block.size) emit(block,rows);
                } else {
                    for (Family f : keys.values()) fit(f,summary,grid);
                    for (Family f : order) emit(f,rows);
                }
            }
            source.check();
            manifest.put("source_sha256",source.sha256());
            manifest.put("group_columns",columns);
            manifest.put("mode",mode);
            manifest.put("input_rows",rowCount);
            manifest.put("complete_p_values",observed);
            manifest.put("families",keys.size());
            manifest.put("failed_families",failed);
            manifest.put("fallback_families",fallback);
            manifest.put("excluded_families",skipped);
            manifest.put("zero_replacements",replaced);
            if (failed > 0) warnings.add(failed + " failed fits. See families.tsv for each error. Exclude FAILED rows from inference.");
            if (fallback > 0) warnings.add(fallback + " failed bootstrap estimates. R002 substitutes pi1=1. Treat these as fallback values only.");
            if (skipped > 0) warnings.add(skipped + " families below --min-rows. Check their input counts in families.tsv.");
            if (failed + fallback + skipped == keys.size()) warnings.add("No family was successfully estimated. Do not use this run for inference.");
            if (replaced > 0) warnings.add(replaced + " exact zeros fitted as Double.MIN_NORMAL. rows.tsv retains the original P values.");
            if (undefinedQ > 0) warnings.add(undefinedQ + " undefined q-values. Review observed zeros and the pFDR calculation.");
            if (rowCount > observed) warnings.add((rowCount-observed) + " missing P values retained and excluded from fitting. Check each family denominator.");
        }
    }
}
