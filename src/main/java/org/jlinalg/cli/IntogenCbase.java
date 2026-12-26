/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** IntOGen v2023 CBaSE stage. The packaged public-domain script implements model fitting. */
final class IntogenCbase {
    private IntogenCbase() {}

    static final String HELP = """
        intogen cbase-prepare --vep PARSED.tsv --reference hg38.fa --out NEW
        intogen cbase-original (--mutations cohort.tsv | --vep PARSED.tsv --reference hg38.fa)
            --datasets CBASE_DIR --python FILE --seed N [--timeout-seconds N] --out NEW
        The Java preparation step writes a plain four-column cohort.tsv. Use the original modified
        v1.0 Python script for positive selection. Python 3 uses a logged compatibility mode.
        Inspect WARNINGS.md and runtime.tsv before using cbase.tsv.gz with intogen fit.
        See docs/literature/intogen/CBASE.md for the six auxiliary files and version constraints.
        """;
    static final String SHA = "4d7488f44390a89834187131a6d1b55a9bd9685304f8c161ef98df93bbc5a2fa";
    private static final List<String> AUXILIARY = List.of("quintuplets.txt","COSMIC_genes_v80.txt",
            "Wang_cell_essential_genes.txt","zero_genes.txt","trinucleotide_occurrences_exons.txt",
            "codons_by_gene.txt.gz");

    private static Path dataset(Map<String,String> opts) throws IOException {
        Path dir = Path.of(FollowupSupport.required(opts,"datasets")).toAbsolutePath().normalize();
        if (!Files.isDirectory(dir)) throw new NoSuchFileException("--datasets directory " + dir);
        if (!Files.exists(dir.resolve("codons_by_gene.txt.gz")) && Files.isDirectory(dir.resolve("cbase")))
            dir = dir.resolve("cbase");
        return dir;
    }

    private static Map<String,String> referenceHashes(Path dir) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        for (String name : AUXILIARY) {
            Path f = dir.resolve(name);
            if (!Files.isRegularFile(f)) throw new NoSuchFileException("Missing CBaSE reference " + f);
            hashes.put(name,FollowupSupport.hash(f));
        }
        return hashes;
    }

    static void unpack(Path path) throws IOException {
        try (var packed = IntogenCbase.class.getResourceAsStream("/org/jlinalg/omics/intogen/cbase.py.gz")) {
            if (packed == null) throw new IOException("CBaSE script missing from this build");
            try (var gzip = new GZIPInputStream(packed)) {
                Files.copy(gzip,path);
            }
        }
        if (!SHA.equals(FollowupSupport.hash(path)))
            throw new IOException("Packaged CBaSE source digest differs from IntOGen v2023");
    }

    static Map<String,Object> run(boolean prepareOnly, Map<String,String> opts, Map<String,Object> manifest,
                                  Path work, Path products, IntogenOriginal original) throws Exception {
        var warnings = new ArrayList<String>();
        boolean fromVep = opts.containsKey("vep");
        if (fromVep == opts.containsKey("mutations") || fromVep != opts.containsKey("reference"))
            throw new IOException("Supply either --vep with --reference or a prepared --mutations table");
        Path cohort = work.resolve("cohort.tsv");
        if (fromVep) {
            IntogenCbaseInputs.prepare(IntogenCli.file(opts,"vep"),IntogenCli.file(opts,"reference"),cohort,warnings);
        } else {
            Files.copy(IntogenCli.file(opts,"mutations"),cohort);
        }
        int rows = IntogenCbaseInputs.validate(cohort);
        int expected = IntogenCbaseInputs.model(rows);
        manifest.put("upstream_commit",IntogenSource.COMMIT);
        manifest.put("cohort_sha256",FollowupSupport.hash(cohort));
        manifest.put("imported_substitutions",rows);
        if (prepareOnly) {
            Files.move(cohort,products.resolve("cohort.tsv"));
            return Map.of("expected_model",expected,"rows",rows,"warnings",warnings);
        }

        long seed = Long.parseLong(FollowupSupport.required(opts,"seed"));
        if (seed < 0 || seed > 0xffffffffL) throw new IOException("Use a seed between 0 and 4294967295");
        Path python = IntogenCli.file(opts,"python");
        Path refs = dataset(opts);
        var hashes = referenceHashes(refs);
        manifest.put("reference_sha256",hashes);
        manifest.put("source_sha256",SHA);
        manifest.put("seed",seed);
        manifest.put("python_sha256",FollowupSupport.hash(python));
        unpack(work.resolve("cbase.py"));
        Path launcher = Files.writeString(work.resolve("cbase_driver.py"),DRIVER);
        manifest.put("driver_sha256",FollowupSupport.hash(launcher));
        try {
            original.invoke(List.of(python.toString(),"-B","-E","-s",launcher.toString(),
                    Long.toString(seed),refs.toString()),"cbase");
        } catch (IntogenOriginal.Unavailable missing) {
            throw new IntogenOriginal.Unavailable(missing.getMessage()
                    + ". Supply Python with compatible NumPy, SciPy, statsmodels and mpmath");
        }
        if (!hashes.equals(referenceHashes(refs))) throw new IOException("CBaSE references changed while fitting");
        Path versions = work.resolve("runtime.tsv");
        if (!Files.isRegularFile(versions)) throw new IOException("No CBaSE runtime metadata. Check cbase.stderr");
        List<String> lines = Files.readAllLines(versions);
        if (lines.size()!=2 || !lines.get(0).equals("mode\tpython\tnumpy\tscipy\tstatsmodels\tmpmath")
                || lines.get(1).split("\t",-1).length!=6)
            throw new IOException("Invalid CBaSE runtime metadata");
        if (lines.get(1).startsWith("python3-compatibility\t"))
            warnings.add("Python 3 compatibility mode changed four print statements and gzip text reading. Compare "
                    + "probabilities only with matching library versions and seed. See runtime.tsv.");
        else if (lines.get(1).startsWith("python2-original\t"))
            warnings.add("The original script used the legacy Python 2.7 runtime. Preserve runtime.tsv for replication.");
        else throw new IOException("Unrecognized CBaSE execution mode");
        Files.copy(versions,products.resolve("runtime.tsv"));
        warnings.add("P042 reports IntOGen v2023. The original study seed, dataset release and numerical environment "
                + "are unverified. Review cbase.stderr and the selected model before fitting. The script reports its "
                + "best objective without an optimizer convergence flag.");
        try (var linesOfLog = Files.lines(work.resolveSibling("cbase.stderr"),java.nio.charset.StandardCharsets.ISO_8859_1)) {
            if (linesOfLog.anyMatch(line -> line.contains("RuntimeWarning") || line.contains("Setting p_")
                    || line.contains("Could not find a converging solution")))
                warnings.add("CBaSE issued numerical diagnostics during fitting or simulation. Inspect cbase.stderr "
                        + "and the parameter estimates before interpreting any gene.");
        }
        if (Files.size(work.resolveSibling("cbase.stdout")) > 0)
            warnings.add("Review cbase.stdout for out-of-range intermediate probabilities.");
        var report = new LinkedHashMap<>(IntogenCbaseResults.collect(work,products,expected,warnings));
        Path audit = work.resolve("simulations.tsv");
        if (!Files.isRegularFile(audit)) throw new IOException("Incomplete CBaSE run. Inspect cbase.stderr");
        var stats = Files.readAllLines(audit);
        if (stats.size()!=2 || !stats.get(0).equals("model\tgenes\texpected\tretained"))
            throw new IOException("CBaSE simulation audit is malformed");
        String[] fields = stats.get(1).split("\t",-1);
        if (fields.length!=4 || !fields[0].equals(report.get("model").toString())
                || !fields[1].equals(report.get("genes").toString()))
            throw new IOException("CBaSE simulation and result counts disagree");
        long draws = Long.parseLong(fields[2]), retained = Long.parseLong(fields[3]);
        if (draws != 100L*Integer.parseInt(fields[1]) || retained < 1 || retained > draws)
            throw new IOException("Inconsistent CBaSE simulation totals");
        if (retained < draws) warnings.add("CBaSE retained " + retained + " of " + draws
                + " simulated gene results. Review the fitted model and runtime before using these probabilities.");
        Files.copy(audit,products.resolve("simulations.tsv"));
        report.put("simulated_rows",retained);
        return report;
    }

    private static final String DRIVER = """
        import sys, os, random, hashlib
        try:
            import numpy, scipy, statsmodels, mpmath
            from statsmodels.stats.multitest import multipletests
            from scipy.optimize import minimize
            import scipy.stats
        except (ImportError, OSError, ValueError) as exc:
            sys.stderr.write("SKIP3. Install compatible NumPy, SciPy, statsmodels and mpmath. %s\\n" % exc)
            sys.exit(3)
        path = 'cbase.py'
        with open(path, 'rb') as f:
            source = f.read()
        if hashlib.sha256(source).hexdigest() != '4d7488f44390a89834187131a6d1b55a9bd9685304f8c161ef98df93bbc5a2fa':
            raise ValueError("Wrong CBaSE source digest")
        seed = int(sys.argv[1])
        sys.argv = [path, 'cohort.tsv', sys.argv[2], '0']
        if sys.version_info[0] == 3:
            # Four Python 2 diagnostics and the gzip text reader. No model or simulation edits.
            source = source.decode('utf-8')
            for diagnostic in ['"m_ppos outside limits:"', 'large_flag, m_ppos',
                               '"k_ppos outside limits:"', 'large_flag, k_ppos']:
                if source.count('print ' + diagnostic) != 1:
                    raise ValueError("Unexpected diagnostic")
                source = source.replace('print ' + diagnostic, 'print(' + diagnostic + ')')
            source = source.replace('with gzip.open(filename) as fin:', "with gzip.open(filename, 'rt') as fin:")
            mode = 'python3-compatibility'
        elif sys.version_info[:2] == (2, 7):
            mode = 'python2-original'
        else:
            sys.exit('SKIP3. Supply Python 2.7 or a supported Python 3 environment.')
        with open('runtime.tsv', 'w') as out:
            out.write('mode\\tpython\\tnumpy\\tscipy\\tstatsmodels\\tmpmath\\n')
            out.write('\\t'.join([mode,sys.version.split()[0],numpy.__version__,scipy.__version__,
                                 statsmodels.__version__,mpmath.__version__]) + '\\n')
        random.seed(seed)
        numpy.random.seed(seed)
        scope = {'__name__':'__main__','__file__':path}
        eval(compile(source, path, 'exec'), scope)
        with open('simulations.tsv', 'w') as out:
            out.write('model\\tgenes\\texpected\\tretained\\n')
            genes = len(scope['pvals_obs'])
            out.write('%d\\t%d\\t%d\\t%d\\n' % (scope['mod_C'], genes, genes * scope['run_no'], len(scope['pvals_sim'])))
        """;
}
