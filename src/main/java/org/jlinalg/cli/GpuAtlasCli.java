/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** R020. GPU neighborhood search on aligned embedding coordinates, with explicit downstream methods. */
final class GpuAtlasCli {
    private GpuAtlasCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                gpu-atlas map --reference REF.tsv --query QUERY.tsv [--labels PAIRS.tsv --order LABELS.txt] --out NEW
                gpu-atlas map --mapping SCPOLI_MAPPING_DIRECTORY --out NEW
                gpu-atlas cluster --input RSS_PCS.tsv --python EXE --out NEW
                Tab-separated id plus numeric features. Use aligned coordinates with identical feature order.
                Map uses 100 Euclidean neighbors and squared Jaccard weights. Clustering uses 20 RSS PCs,
                30 cosine neighbors, UMAP connectivities and weighted Leiden at resolution 80.
                Both require an FP64 OpenCL GPU. Select --device 0 (zero-based). No silent CPU fallback.
                Clustering runs the downstream UMAP and Leiden steps on CPU. See docs/literature/gpu-atlas.md
                for versions and --timeout-seconds. Missing inputs, device or runtime skip (3). Errors exit 2.
                """);
            return 0;
        }
        try {
            boolean cluster=switch(args[0]) {
                case "cluster" -> true;
                case "map" -> false;
                default -> throw new IOException("Select map or cluster");
            };
            var keys=cluster ? Set.of("input","out","device","python","timeout-seconds")
                    : Set.of("reference","query","out","device","labels","order","mapping");
            var opt=options(Arrays.copyOfRange(args,1,args.length),keys);
            return execute("gpu-atlas",args[0],opt,out,err,(dir,m,w)->run(cluster,opt,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See gpu-atlas --help.");
            return 2;
        }
    }

    record Embedding(String[] features,List<String> ids,double[][] x) {}
    static Embedding read(Path file,boolean rss) throws IOException {
        try (var r=textReader(file)) {
            String line=r.readLine();
            if (line==null) throw new IOException("Missing coordinate header");
            String[] header=line.split("\t",-1);
            if (header.length<2 || !Set.of("cell","id").contains(header[0]))
                throw new IOException("Begin with id or cell and tab-separated feature names");
            int d=header.length-1;
            if (rss && d!=20) throw new IOException("Provide the 20 RSS principal components used in R020");
            var seen=new HashSet<String>();
            for (String key:header)
                if (key.isBlank() || !seen.add(key)) throw new IOException("Missing or repeated column name");
            seen.clear();
            var names=new ArrayList<String>();
            var data=new ArrayList<double[]>();
            while ((line=r.readLine())!=null) {
                String[] v=line.split("\t",-1);
                if (v.length!=header.length || v[0].isBlank() || !seen.add(v[0]))
                    throw new IOException("Missing or duplicate id or wrong field count at row "+(data.size()+2));
                double[] row=new double[d];
                double norm=0;
                for (int j=0;j<d;j++) {
                    row[j]=finite(v[j+1],header[j+1]);
                    if (Math.abs(row[j])>1e140) throw new IOException("Rescale extreme coordinates");
                    norm=Math.hypot(norm,row[j]);
                }
                if (rss) {
                    if (norm==0) throw new IOException("Zero length RSS vector at row "+(data.size()+2));
                    for (int j=0;j<d;j++) row[j]/=norm;
                }
                names.add(v[0]);
                data.add(row);
            }
            if (data.isEmpty()) throw new IOException("No observations");
            return new Embedding(Arrays.copyOfRange(header,1,header.length),names,data.toArray(double[][]::new));
        }
    }

    private static Path input(Map<String,String> opt,Map<String,Object> m,String key,Path mapping,String filename)
            throws IOException {
        Path p=mapping==null ? Path.of(required(opt,key)) : mapping.resolve(filename);
        if (!Files.isRegularFile(p)) throw new Unavailable("Supply a readable "+key+" file at "+p);
        m.put(key+"_sha256",hash(p));
        return p;
    }

    static void labels(Path pairs,Path order,Embedding ref,Path dir) throws IOException {
        var levels=Files.readAllLines(order);
        var groups=new HashSet<String>();
        for (String v:levels)
            if (v.isBlank() || v.contains("\t") || !groups.add(v)) throw new IOException("Invalid label order");
        try (var reader=Files.newBufferedReader(pairs)) {
            for (String id:ref.ids) {
                String line=reader.readLine();
                String[] row=line==null ? new String[0] : line.split("\t",-1);
                if (row.length!=2 || !id.equals(row[0]) || !groups.contains(row[1]))
                    throw new IOException("Match reference ids, order and label dictionary. Omit the label header");
            }
            if (reader.readLine()!=null) throw new IOException("Extra reference labels");
        }
        Files.copy(order,dir.resolve("labels.txt"));
        Files.copy(pairs,dir.resolve("reference-labels.tsv"));
    }

    private static void run(boolean cluster,Map<String,String> opt,Path dir,Map<String,Object> m,
                            List<String> w) throws Exception {
        int device=integer(opt,"device",0,0,65535);
        Path mapping=null;
        if (opt.containsKey("mapping")) {
            mapping=Path.of(required(opt,"mapping"));
            if (!Set.of("mapping","out","device").containsAll(opt.keySet()))
                throw new IOException("Use --mapping by itself or supply separate files");
        }
        int k=cluster ? 30 : 100;
        var ref=read(input(opt,m,cluster?"input":"reference",mapping,"reference-sampled.tsv"),cluster);
        if (ref.x.length<k) throw new IOException("Need at least "+k+" reference rows");
        var q=cluster ? null : read(input(opt,m,"query",mapping,"query-sampled.tsv"),false);
        if (q!=null && !Arrays.equals(ref.features,q.features)) throw new IOException("Feature names or order differ");
        boolean transfer=mapping!=null || opt.containsKey("labels") || opt.containsKey("order");
        if (transfer) labels(input(opt,m,"labels",mapping,"reference-labels.tsv"),
                input(opt,m,"order",mapping,"labels.txt"),ref,dir);
        String python=cluster ? required(opt,"python") : null;
        if (cluster && !Files.isRegularFile(Path.of(python)))
            throw new Unavailable("Supply --python with a full path to the interpreter from gpu-atlas.md");
        m.put("reference_rows",ref.x.length);
        m.put("dimensions",ref.features.length);
        m.put("metric",cluster?"cosine":"euclidean");
        m.put("k",k);
        m.put("implementation","OpenCL FP64 exact search");
        Files.write(dir.resolve("reference-ids.txt"),ref.ids);
        if (q!=null) {
            m.put("query_rows",q.x.length);
            Files.write(dir.resolve("query-ids.txt"),q.ids);
        }
        try (var gpu=AtlasGpu.create(device,m)) {
            gpu.fit(ref.x);
            graph(gpu,ref,q,k,dir,m,w);
        }
        if (transfer) m.put("predictions",ScPoliCli.transfer(dir,w));
        if (cluster) {
            m.put("resolution",80);
            m.put("seed",0);
            cluster(dir,Path.of(python).toAbsolutePath(),integer(opt,"timeout-seconds",3600,1,86400),ref.x.length);
            w.add("OpenCL constructed the neighborhoods. CPU UMAP and leidenalg produced connectivities and clusters. RAPIDS was not run.");
        }
    }

    private static void graph(AtlasGpu gpu,Embedding ref,Embedding query,int k,Path dir,
                              Map<String,Object> m,List<String> warnings) throws IOException {
        int[][] sorted=query==null ? null : new int[ref.x.length][];
        int ties;
        try (var ids=Files.newBufferedWriter(dir.resolve("reference-neighbors.tsv"));
             var distances=Files.newBufferedWriter(dir.resolve("reference-distances.tsv"))) {
            ties=gpu.find(ref.x,true,query==null,k,(i,row,d)->{
                write(ids,row);write(distances,d);
                if (sorted!=null) {
                    Arrays.sort(row);
                    sorted[i]=row;
                }
            });
        }
        m.put("reference_cutoff_ties",ties);
        if (query!=null) {
            try (var ids=Files.newBufferedWriter(dir.resolve("query-neighbors.tsv"));
                 var distances=Files.newBufferedWriter(dir.resolve("query-distances.tsv"));
                 var weights=Files.newBufferedWriter(dir.resolve("query-weights.tsv"))) {
                int more=gpu.find(query.x,false,false,k,(i,row,d)->{
                    write(ids,row);write(distances,d);
                    int[] ordered=row.clone();
                    Arrays.sort(ordered);
                    for (int j=0;j<k;j++) d[j]=ScPoliCli.weight(ordered,sorted[row[j]]);
                    write(weights,d);
                });
                m.put("query_cutoff_ties",more);
                ties+=more;
            }
        }
        if (ties>0) warnings.add(ties+" rows tied at the neighbor cutoff. Self ranks first for the reference, then ties use reference row order.");
    }
    private static void write(Writer out,int[] values) throws IOException {
        for (int i=0;i<values.length;i++) {
            if (i>0) out.write('\t');
            out.write(Integer.toString(values[i]));
        }
        out.write('\n');
    }
    private static void write(Writer out,double[] values) throws IOException {
        for (int i=0;i<values.length;i++) {
            if (i>0) out.write('\t');
            out.write(Double.toString(values[i]));
        }
        out.write('\n');
    }

    private static void cluster(Path dir,Path python,int timeout,int cells) throws Exception {
        var pb=new ProcessBuilder(python.toString(),"-I","-B","-c",CLUSTER);
        pb.directory(dir.toFile());
        pb.environment().put("NUMBA_NUM_THREADS","1");
        pb.environment().put("OMP_NUM_THREADS","1");
        pb.environment().put("OPENBLAS_NUM_THREADS","1");
        var log=dir.resolve("clustering.log");
        pb.redirectErrorStream(true).redirectOutput(log.toFile());
        Process p=pb.start();
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("Leiden timed out. Check graph size and increase --timeout-seconds");
        } finally {
            if (p.isAlive()) p.destroyForcibly().waitFor();
        }
        if (p.exitValue()!=0) {
            String msg=Files.readString(log).strip();
            msg=msg.substring(Math.max(0,msg.length()-600));
            if (p.exitValue()==3) throw new Unavailable(msg);
            throw new IOException("Clustering failed. "+msg);
        }
        try (var lines=Files.lines(dir.resolve("clusters.tsv"))) {
            if (lines.count()!=cells+1 || Files.size(dir.resolve("connectivities.npz"))==0)
                throw new IOException("Incomplete Leiden outputs");
        }
    }
    private static final String CLUSTER="""
        import sys, importlib.metadata as md
        from pathlib import Path
        packages = {'numpy':'2.2.6','scipy':'1.15.3','umap-learn':'0.5.7','igraph':'0.11.9','leidenalg':'0.10.2'}
        try:
            for key, version in packages.items():
                if md.version(key)!=version:
                    raise ImportError(f'Need {key}=={version}')
            import numpy as np, igraph as ig, leidenalg as la
            from scipy import sparse
            from umap.umap_ import fuzzy_simplicial_set
        except (ImportError, OSError) as ex:
            print(ex, 'Install docs/literature/gpu-atlas/requirements.txt in the selected environment')
            sys.exit(3)
        ids=Path('reference-ids.txt').read_text(encoding='utf8').splitlines()
        idx=np.loadtxt('reference-neighbors.tsv',dtype=np.int32,delimiter='\\t')
        dist=np.loadtxt('reference-distances.tsv',dtype=np.float32,delimiter='\\t')
        if idx.shape!=dist.shape or idx.shape!=(len(ids),30):
            raise ValueError('Bad RSS graph shape')
        graph=fuzzy_simplicial_set(sparse.coo_matrix((len(ids),1)),30,None,None,
            knn_indices=idx,knn_dists=dist,set_op_mix_ratio=1.,local_connectivity=1.)[0].tocsr()
        graph.eliminate_zeros()
        graph.sort_indices()
        if not np.isfinite(graph.data).all() or np.any(graph.data<0) or graph.nnz==0:
            raise ValueError('Invalid connectivities')
        sparse.save_npz('connectivities.npz',graph)
        r,c=graph.nonzero()
        g=ig.Graph(n=len(ids),edges=np.column_stack((r,c)),directed=True)
        part=la.find_partition(g,la.RBConfigurationVertexPartition,weights=graph.data.astype(np.float64),
                               resolution_parameter=80,seed=0,n_iterations=-1)
        with open('clusters.tsv','w',encoding='utf8',newline='') as f:
            f.write('cell\\tcluster\\n')
            for name,k in zip(ids,part.membership):
                f.write(f'{name}\\t{k}\\n')
        print('resolution=80 seed=0 directed=True weighted=True n_iterations=-1',packages)
        print('edges',graph.nnz,'communities',len(part),'quality',part.quality())
        """;
}
