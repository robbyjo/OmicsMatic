/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R005 serial tumor SNV fractions, using the authors' PyClone-VI release. */
final class PycloneViCli {
    private PycloneViCli() {}
    private static final String HELP = """
            pyclone-vi prepare --input SNVS.tsv --out NEW
            pyclone-vi fit --input SNVS.tsv --python EXE [--seed INT] [--timeout 1800] --out NEW
              Supply one patient with two or more samples. Required columns are chromosome,
              mutation_id, sample_id, ref_counts, alt_counts, major_cn, minor_cn, normal_cn,
              tumour_content. Optional error_rate defaults to 0.001.
              Review excluded.tsv for X/Y, zero major copy number and incomplete mutations.
              Fit uses upstream tag 0.1.2 defaults. Set --seed for reproducible initialization.
              SKIP3. Restore input or install the pinned dependencies. FAIL2. Check data or fit.
              See docs/literature/pyclone-vi.md and retry in a new output directory.
            """;
    private static final String[] COLUMNS = {"mutation_id","sample_id","ref_counts","alt_counts",
            "major_cn","minor_cn","normal_cn","tumour_content","error_rate"};
    private record Observation(String mutation, String sample) {}
    private record Counts(int ref, int alt, int major, int minor, int normal, double purity, double error) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            boolean fit=args[0].equals("fit");
            if (!fit && !args[0].equals("prepare")) throw new IllegalArgumentException("Choose prepare or fit");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), fit
                    ? Set.of("input","out","python","timeout","seed") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("pyclone-vi",args[0],opts,out,err,(dir,m,w) -> {
                Pin file=input(opts,"input");
                m.put("input_sha256",file.sha256());
                var notices=new ArrayList<String>();
                Set<Observation> expected=prepare(file.path(),dir,m,notices);
                file.check();
                if (fit) fit(dir,opts,expected,m,notices);
                w.addAll(notices);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pyclone-vi --help.");
            return 2;
        }
    }

    private static int count(CSVRecord r,String col) throws IOException {
        try {
            int n=Integer.parseInt(field(r,col));
            if (n>=0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a nonnegative integer in " + col + " at row " + r.getRecordNumber());
    }

    private static String id(CSVRecord row,String key) throws IOException {
        String s=field(row,key);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Remove whitespace padding and controls from " + key);
        return s;
    }

    private static Set<Observation> prepare(Path file,Path dir,Map<String,Object> m,List<String> w) throws Exception {
        Map<String,String> chromosomes=new LinkedHashMap<>();
        Set<String> samples=new LinkedHashSet<>();
        Set<Observation> observed=new HashSet<>();
        Map<Observation,Counts> rows=new LinkedHashMap<>();
        Map<String,Double> purities=new HashMap<>();
        Map<String,String> excluded=new LinkedHashMap<>();
        Map<String,Integer> available=new HashMap<>();
        try (var table=open(file,"chromosome","mutation_id","sample_id","ref_counts","alt_counts","major_cn",
                "minor_cn","normal_cn","tumour_content")) {
            boolean errorRate=table.getHeaderNames().contains("error_rate");
            for (var r : table) {
                String mut=id(r,"mutation_id"), sample=id(r,"sample_id");
                String chrom=field(r,"chromosome").toUpperCase(Locale.ROOT).replaceFirst("^CHR","");
                if (!chrom.matches("[1-9]|1[0-9]|2[0-2]|X|Y"))
                    throw new IOException("Supply human chromosome labels 1 to 22, X or Y");
                chromosomes.putIfAbsent(mut,chrom);
                if (!chromosomes.get(mut).equals(chrom)) throw new IOException("Conflicting chromosomes for " + mut);
                samples.add(sample);
                Observation key=new Observation(mut,sample);
                if (!observed.add(key)) throw new IOException("Duplicate mutation and sample at row " + r.getRecordNumber());
                if (chrom.equals("X") || chrom.equals("Y")) {
                    excluded.put(mut,"sex_chromosome");
                    continue;
                }
                int ref=count(r,"ref_counts"), alt=count(r,"alt_counts");
                int major=count(r,"major_cn"), minor=count(r,"minor_cn");
                int normal=positive(field(r,"normal_cn"),"normal_cn");
                double purity=number(field(r,"tumour_content"),"tumour_content");
                double error=errorRate ? number(field(r,"error_rate"),"error_rate") : .001;
                if (minor>major || purity<=0 || purity>1 || error<=0 || error>=.5)
                    throw new IOException("Check major/minor CN, purity and error rate at row " + r.getRecordNumber());
                purities.putIfAbsent(sample,purity);
                if (purities.get(sample)!=purity) throw new IOException("Conflicting tumour_content for " + sample);
                rows.put(key,new Counts(ref,alt,major,minor,normal,purity,error));
                available.merge(mut,1,Integer::sum);
                if (major==0) excluded.put(mut,"zero_major_cn");
            }
        }
        if (samples.size()<2) throw new IOException("Supply at least two time points for one patient");
        for (String mut : chromosomes.keySet()) {
            if (available.getOrDefault(mut,0)!=samples.size()) excluded.putIfAbsent(mut,"missing_sample");
        }
        try (var rejected=output(dir,"excluded.tsv","mutation_id","chromosome","reason")) {
            for (String mut : chromosomes.keySet())
                if (excluded.containsKey(mut)) rejected.printRecord(mut,chromosomes.get(mut),excluded.get(mut));
        }
        if (!excluded.isEmpty()) w.add("Excluded " + excluded.size() + " mutations. Review excluded.tsv before analysis.");
        Set<Observation> kept=new HashSet<>();
        int zeroDepth=0;
        try (var table=output(dir,"input.tsv",COLUMNS)) {
            for (var entry : rows.entrySet()) {
                Observation key=entry.getKey();
                if (excluded.containsKey(key.mutation())) continue;
                kept.add(key);
                Counts c=entry.getValue();
                if (c.ref()==0 && c.alt()==0) zeroDepth++;
                table.printRecord(key.mutation(),key.sample(),c.ref(),c.alt(),c.major(),c.minor(),
                        c.normal(),c.purity(),c.error());
            }
        }
        if (kept.isEmpty()) throw new IOException("No autosomal SNVs with positive major copy number across all samples");
        if (zeroDepth>0) w.add("Retained " + zeroDepth + " zero-depth observations. Check coverage before interpreting fractions.");
        m.put("samples",samples.size());
        m.put("mutations",kept.size()/samples.size());
        m.put("excluded_mutations",excluded.size());
        return kept;
    }


    private static final String COMMIT="6607ea19d26095455f4dfee49d9e441954555270";
    // The tag's own setup.py still declares 0.1.1. Verify the installed sources instead.
    private static final String PROVIDER="""
            import hashlib, importlib.util, os, sys
            from pathlib import Path
            required = {
                '__init__.py':'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855',
                'cli.py':'e83ce9143ec84862c84398805c07c54b9452d5f430d28ceab0cfa29b224cc020',
                'data.py':'8cdb095346958225a40ea4557064ab92e10146b94f86740a87b9d5bed5df4cfc',
                'inference.py':'eb99bf72d4bc9050b9d1bc53b9251366bf7568ffa008ab3439d8a0c680b497ee',
                'math_utils.py':'50ffeb72466faaadb2e0771697b950e3fc529f7bf4ba09535ad529fa6727d67b',
                'post_process.py':'e278d07aaca23d9c96abdd88372ce45eb361211919e2a4b079a7d6f6a752dc48',
                'run.py':'9c389d3a81569abae281cf6b8d26f9ea2cef80d3988fad6627088d8c344de73c'
            }
            spec = importlib.util.find_spec('pyclone_vi')
            if spec is None or not spec.origin:
                print('Missing pyclone_vi', file=sys.stderr)
                sys.exit(3)
            for name, digest in required.items():
                src = Path(spec.origin).with_name(name)
                if not src.is_file() or hashlib.sha256(src.read_bytes().replace(b'\\r\\n', b'\\n')).hexdigest() != digest:
                    print('Wrong PyClone-VI source for tag 0.1.2:', name, file=sys.stderr)
                    sys.exit(3)
            # Windows NumPy 1.x builds int32 arrays for cn, but this tag's jitclass requires int64.
            if os.name == 'nt':
                os.environ['NUMBA_DISABLE_JIT'] = '1'
            try:
                import numpy as np, pandas as pd, h5py, numba, scipy
                from pyclone_vi import run
            except (ImportError, OSError) as exc:
                print(exc, file=sys.stderr)
                sys.exit(3)
            if np.__version__ != '1.23.5':
                print('The upstream code needs NumPy 1.23.5 with np.float', file=sys.stderr)
                sys.exit(3)
            with open('versions.txt','w') as handle:
                print(sys.version, file=handle)
                print('NUMBA_DISABLE_JIT', numba.config.DISABLE_JIT, file=handle)
                for mod in np, pd, h5py, numba, scipy:
                    print(mod.__name__, mod.__version__, file=handle)
            raw = pd.read_csv('input.tsv', sep='\\t', dtype=str, keep_default_na=False)
            inferred = pd.read_csv('input.tsv', sep='\\t')
            for name in ('mutation_id', 'sample_id'):
                if not raw[name].equals(inferred[name]):
                    sys.exit('Supply text identifiers with a nonnumeric prefix and avoid missing-value tokens for '+name)
            seed = None if sys.argv[1] == 'random' else int(sys.argv[1])
            run.fit('input.tsv', 'fit.h5', seed=seed)
            with h5py.File('fit.h5','r') as handle:
                trace = handle['stats/elbo'][()]
                if not np.isfinite(trace).all():
                    sys.exit('Nonfinite ELBO. Review input counts and copy numbers.')
                if len(trace) > 10000 or (np.diff(trace) < 0).any():
                    Path('check-elbo.txt').write_text('Review stats/elbo in fit.h5 for decreases or the iteration limit.')
            run.write_results_file('fit.h5', 'results.tsv')
            """;

    private static void fit(Path dir,Map<String,String> opts,Set<Observation> expected,
                            Map<String,Object> m,List<String> w) throws Exception {
        int timeout=FollowupSupport.integer(opts,"timeout",1800,1,604800);
        String seed=opts.containsKey("seed")
                ? Integer.toString(FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE)) : "random";
        m.put("seed",seed);
        m.put("pyclone_vi_commit",COMMIT);
        Files.writeString(dir.resolve("provider.py"),PROVIDER);
        Path log=dir.resolve("fit.log");
        String exe=FollowupSupport.executable(FollowupSupport.required(opts,"python"));
        int code=process(List.of(exe,"-I","-B","-X","utf8","provider.py",seed),log,dir,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(
                "Install docs/literature/pyclone-vi/requirements.txt in a dedicated Python 3.11 environment. "+diagnostic(log));
        if (code!=0) throw new IOException("PyClone-VI exited " + code + ". " + diagnostic(log));
        if (Files.exists(dir.resolve("check-elbo.txt"))) w.add(Files.readString(dir.resolve("check-elbo.txt")));
        for (String file : List.of("results.tsv","fit.h5","versions.txt"))
            if (!Files.isRegularFile(dir.resolve(file)) || Files.size(dir.resolve(file))==0)
                throw new IOException("Expected PyClone-VI output " + file + ". Check --python");
        Map<String,Integer> assignments=new HashMap<>();
        try (var table=open(dir.resolve("results.tsv"),"mutation_id","sample_id","cluster_id",
                "cellular_prevalence","cellular_prevalence_std","cluster_assignment_prob")) {
            for (var r : table) {
                String mut=id(r,"mutation_id");
                if (!expected.remove(new Observation(mut,id(r,"sample_id"))))
                    throw new IOException("Unexpected or duplicate mutation/sample in PyClone-VI output");
                int cluster=count(r,"cluster_id");
                assignments.putIfAbsent(mut,cluster);
                if (cluster>=10 || assignments.get(mut)!=cluster)
                    throw new IOException("Inconsistent cluster assignments for " + mut);
                for (String col : List.of("cellular_prevalence","cellular_prevalence_std","cluster_assignment_prob")) {
                    double value=number(field(r,col),col);
                    if (value<0 || value>1) throw new IOException("Out-of-bounds PyClone-VI result in " + col);
                }
            }
        }
        if (!expected.isEmpty()) throw new IOException("Missing mutation/sample in PyClone-VI output");
        m.put("clusters",new HashSet<>(assignments.values()).size());
    }
}
