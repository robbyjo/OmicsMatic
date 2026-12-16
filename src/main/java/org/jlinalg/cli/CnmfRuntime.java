/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.integer;
import static org.jlinalg.cli.FollowupSupport.required;

/** Pinned cNMF. Use opaque ordinal IDs to prevent pandas from rewriting numeric or NA-like identifiers. */
final class CnmfRuntime {
    private CnmfRuntime() {}

    static List<Integer> grid(String spec, int selected) throws IOException {
        if (spec==null) return List.of(selected);
        String[] parts = spec.split(":",-1);
        if (parts.length!=3) throw new IOException("Use --grid FIRST:LAST:STEP");
        int start = positive(parts[0],"first K"), end = positive(parts[1],"last K"), step = positive(parts[2],"K step");
        if (start<2 || start>end || end>10000 || (end-start)%step!=0)
            throw new IOException("Choose an inclusive K grid from 2 to 10000 with a step dividing the range");
        List<Integer> ks = new ArrayList<>();
        for (long k=start;k<=end;k+=step) ks.add((int)k);
        if (!ks.contains(selected)) throw new IOException("Include the selected --k in --grid");
        return ks;
    }

    private static int copyCounts(Path input, Path scratch, int genes, int maxK) throws IOException {
        var cells = new HashSet<String>();
        try (var t = open(input,"cell");
             var raw = Files.newBufferedWriter(scratch.resolve("counts.tsv"));
             var names = Files.newBufferedWriter(scratch.resolve("cells"));
             var features = Files.newBufferedWriter(scratch.resolve("genes"))) {
            var columns = t.getHeaderNames();
            if (!columns.get(0).equals("cell") || columns.size()<=genes || maxK>genes)
                throw new IOException("Start with cell and set --genes between the maximum K and available gene count");
            boolean[] positive = new boolean[columns.size()];
            raw.write("cell");
            for (int j=1;j<columns.size();j++) {
                raw.write("\tg"+(j-1));
                features.write(CnmfReport.identifier(columns.get(j))+"\n");
            }
            raw.newLine();
            for (var r : t) {
                String cell = CnmfReport.identifier(field(r,"cell"));
                if (!cells.add(cell)) throw new IOException("Duplicate cell at record " + r.getRecordNumber());
                names.write(cell+"\n");
                raw.write("c"+(cells.size()-1));
                boolean nonzero = false;
                for (int j=1;j<columns.size();j++) {
                    int count;
                    try {
                        count = Integer.parseInt(r.get(j));
                        if (count<0) throw new NumberFormatException();
                    } catch (NumberFormatException ex) {
                        throw new IOException("Use nonnegative integer counts at record " + r.getRecordNumber());
                    }
                    if (count>0) positive[j] = nonzero = true;
                    raw.write('\t');
                    raw.write(count + ".0"); // Scanpy normalizes in-place and requires floating-point storage.
                }
                if (!nonzero) throw new IOException("Remove all-zero cells before fitting");
                raw.newLine();
            }
            if (cells.size()<maxK) throw new IOException("Supply at least as many cells as the largest K");
            for (int j=1;j<columns.size();j++) if (!positive[j]) throw new IOException("Remove all-zero genes before fitting");
        }
        return cells.size();
    }

    static void fit(Map<String,String> o, Path dir, Map<String,Object> m, List<String> warnings) throws Exception {
        var counts = input(o,"counts");
        int k = positive(required(o,"k"),"K");
        if (k<2 || k>10000) throw new IOException("Choose --k between 2 and 10000");
        var ks = grid(o.get("grid"),k);
        int genes = integer(o,"genes",2000,2,Integer.MAX_VALUE);
        int repeats = integer(o,"replicates",100,4,100000);
        int seed = integer(o,"seed",14,0,Integer.MAX_VALUE);
        int timeout = integer(o,"timeout",86400,1,Integer.MAX_VALUE);
        double density = FollowupSupport.number(o,"density",0.3);
        if (density<=0 || density>2) throw new IOException("Use a density threshold in (0,2]");
        String python = FollowupSupport.executable(required(o,"python"));
        Path scratch = Files.createDirectory(dir.resolve("engine"));
        int n = copyCounts(counts.path(),scratch,genes,ks.get(ks.size()-1));
        counts.check();
        Path script = Files.writeString(scratch.resolve("run.py"),CODE);
        Path log = dir.resolve("provider.log").toAbsolutePath();
        String ranks = String.join(",",ks.stream().map(Object::toString).toList());
        int status = process(List.of(python,"-I","-B","-X","utf8","run.py",""+k,""+repeats,""+seed,""+genes,
                ranks,""+density), log, scratch, timeout);
        if (status==3) throw new VariantScoreAnalysis.Unavailable("Restore cNMF 1.3.4 and dependencies. " + diagnostic(log));
        if (status!=0) throw new IOException("cNMF failed. Check selected counts, replicates and density. " + diagnostic(log));
        String last = "";
        boolean warning = false;
        try (var lines = Files.newBufferedReader(log)) {
            for (String line; (line=lines.readLine())!=null;) {
                if (!line.isBlank()) last = line;
                if (line.toLowerCase(Locale.ROOT).contains("warning")) warning = true;
            }
        }
        if (!last.startsWith("FINISHED "+n+" ")) throw new IOException("Incomplete cNMF run. Verify the provider");
        for (String file : List.of("usage","spectra","provider","selected-genes","tpm","density","consensus","grid"))
            if (!Files.isRegularFile(dir.resolve(file+".tsv")) || Files.size(dir.resolve(file+".tsv"))==0)
                throw new IOException("Missing cNMF product " + file);
        if (warning) warnings.add("WARNING. Inspect provider.log for upstream warnings before using the fit.");
        warnings.add("WARNING. Inspect stability and error in grid.tsv. K is user selected. Review density exclusions before interpretation.");
        m.put("upstream","cnmf 1.3.4");
        m.put("seed",seed);
        m.put("grid",ks);
        m.put("replicates",repeats);
        m.put("hvg",genes);
        m.put("density",density);
        m.put("runner_sha256",FollowupSupport.hash(script));
        counts.check();
        FollowupSupport.removeTree(scratch);
    }

    private static final String CODE = """
            import sys, os, hashlib
            from importlib.metadata import version
            from pathlib import Path
            for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
                os.environ[key] = '1'
            os.environ.update(NUMBA_CACHE_DIR=str(Path.cwd()/'numba'), MPLBACKEND='Agg', MPLCONFIGDIR=str(Path.cwd()/'mpl'))
            try:
                from cnmf import cnmf as provider
                import numpy as np
                import pandas as pd
                import scanpy as sc
                import anndata as ad
                digest = hashlib.sha256(Path(provider.__file__).read_bytes()).hexdigest()
                if version('cnmf') != '1.3.4' or digest != '0eaea96b976d7d69f71bd0e9dd521e1be3ea6fc4f3ce75917a32845c00bcab80':
                    raise ImportError('Install the unmodified cNMF 1.3.4 PyPI wheel')
            except Exception as exc:
                print('Restore the Python packages in docs/literature/cnmf/requirements.txt.', exc)
                sys.exit(3)

            k, repeats, seed, hvg = map(int,sys.argv[1:5])
            grid = [int(x) for x in sys.argv[5].split(',')]
            density = float(sys.argv[6])
            cells = Path('cells').read_text(encoding='utf8').splitlines()
            genes = Path('genes').read_text(encoding='utf8').splitlines()
            out = Path.cwd().parent
            def table(name,frame,label):
                if not np.isfinite(frame.to_numpy()).all():
                    raise ValueError('Nonfinite '+name+'. Check constant genes, unsupported programs or cells with no variable gene counts.')
                frame.to_csv(out/name, sep='\\t', index_label=label, encoding='utf8')
            with (out/'provider.tsv').open('w', encoding='utf8') as f:
                print('component\\tversion_or_sha256',file=f)
                for key in ('cnmf','scikit-learn','scipy','pandas','scanpy','anndata','numpy'):
                    print(key,version(key),sep='\\t',file=f)
                print('cnmf.py',digest,sep='\\t',file=f)

            model = provider.cNMF(output_dir='.',name='fit')
            # cNMF uses a uint32 seed range without specifying the C-long width on Windows.
            # Widen only this call during parameter generation. Restore before any factorization.
            draw = np.random.randint
            def seed_range(low, high=None, size=None, **kwargs):
                if low == 1 and high == 2**32-1 and 'dtype' not in kwargs:
                    kwargs['dtype'] = np.int64
                return draw(low, high, size, **kwargs)
            if np.dtype('l').itemsize == 4:
                print('WARNING. Widening only cNMF seed draws to int64 for 32-bit C long.')
                np.random.randint = seed_range
            try:
                model.prepare('counts.tsv', components=grid, n_iter=repeats, seed=seed, num_highvar_genes=hvg)
            finally:
                np.random.randint = draw
            norm = sc.read_h5ad(model.paths['normalized_counts'])
            if (np.asarray(norm.X.sum(axis=1)).reshape(-1) <= 0).any():
                raise ValueError('Cells with zero selected counts. Review --genes and input filtering.')
            del norm
            model.factorize()
            model.combine()
            read = provider.load_df_from_npz
            def check(frame,key):
                if frame.shape[0] != key or not np.isfinite(frame.to_numpy()).all():
                    raise ValueError('Incomplete or nonfinite provider result')
            stats = []
            for candidate in grid:
                s = model.consensus(candidate, skip_density_and_return_after_stats=True, show_clustering=False).stats
                stats.append([candidate,s['stability'],s['prediction_error']])
            grid_stats = pd.DataFrame(stats, columns=['k','stability','prediction_error']).set_index('k')
            table('grid.tsv', grid_stats, 'k')
            model.consensus(k,density_threshold=density,show_clustering=False)
            suffix = (k,str(density).replace('.','_'))
            weights = read(model.paths['consensus_usages'] % suffix)
            scores = read(model.paths['gene_spectra_score'] % suffix).T
            tpm = read(model.paths['gene_spectra_tpm'] % suffix).T
            selected = read(model.paths['consensus_stats'] % suffix)
            distances = read(model.paths['local_density_cache'] % k)
            check(distances,k*repeats)
            table('density.tsv',distances,'replicate_program')
            table('consensus.tsv',selected,'statistic')
            def labels(frame, keys, prefix):
                if list(frame.index) != [prefix+str(i) for i in range(len(keys))] or list(frame.columns) != list(range(1,k+1)):
                    raise ValueError('Provider axis mismatch')
                frame.index = keys
            labels(weights,cells,'c')
            labels(scores,genes,'g')
            labels(tpm,genes,'g')
            if (weights<0).any().any() or (weights.sum(axis=1)<=0).any() or (tpm<0).any().any():
                raise ValueError('Check zero usage or negative weights')
            table('usage.tsv', weights.div(weights.sum(axis=1),axis=0), 'cell')
            table('spectra.tsv', scores, 'gene')
            table('tpm.tsv', tpm, 'gene')
            ids = Path(model.paths['nmf_genes_list']).read_text().splitlines()
            if len(set(ids))!=hvg or len(ids)!=hvg:
                raise ValueError('Check the selected highly variable genes')
            with (out/'selected-genes.tsv').open('w',encoding='utf8') as f:
                print('gene',file=f)
                for i in ids:
                    print(genes[int(i[1:])],file=f)
            print('FINISHED',len(cells),len(genes),int((distances.iloc[:,0]<density).sum()))
            """;
}
