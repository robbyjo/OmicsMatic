/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R021 two-study label alignment from an existing joint latent representation. */
final class CellHintCli {
    private CellHintCli() {}

    private static final String HELP = """
            cellhint prepare --input CELLS.tsv --out NEW
            cellhint harmonize --input CELLS.tsv --python EXE [--timeout 1800] --out NEW
              Use columns cell, dataset, label, then numerical coordinates from one joint
              latent representation. Supply two datasets with unique cell IDs.
              Prepare reports native per-label counts and centroids. Harmonize also runs
              CellHint 1.0.0 harmonize and treeplot. Review the tree and independent marker
              evidence before adopting labels. See docs/literature/cellhint.md.
              SKIP3. Restore input or install the pinned environment.
              FAIL2. Check identifiers, coordinates and upstream diagnostics.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed=switch (args[0]) {
                case "prepare" -> Set.of("input","out");
                case "harmonize" -> Set.of("input","out","python","timeout");
                default -> throw new IllegalArgumentException("Choose prepare or harmonize");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("cellhint",args[0],opts,out,err,(dir,m,w) -> {
                Pin file=input(opts,"input");
                m.put("input_sha256",file.sha256());
                var cells=prepare(file.path(),dir,m);
                file.check();
                if (args[0].equals("harmonize")) align(opts,dir,cells,m,w);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See cellhint --help.");
            return 2;
        }
    }

    private record Label(String dataset,String label) {}

    private static final class Centroid {
        int count;
        final double[] sum;
        Centroid(int dimensions) { sum=new double[dimensions]; }
    }

    private static String id(CSVRecord row,String name) throws IOException {
        String s=field(row,name);
        boolean reserved=!name.equals("cell") && (
                s.contains("_____") || s.contains("CXCXCXCX") ||
                s.contains("=") || s.contains("∋") || s.contains("∈") ||
                Set.of("UNASSIGNED","NONE","UNRESOLVED").contains(s) ||
                name.equals("dataset") && Set.of("relation","__relation").contains(s));
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl) || reserved)
            throw new IOException("Check reserved or invalid "+name+" at row "+row.getRecordNumber());
        return s;
    }

    private static Map<String,Label> prepare(Path input,Path dir,Map<String,Object> manifest) throws IOException {
        var cells=new HashMap<String,Label>();
        var types=new LinkedHashMap<Label,Centroid>();
        var datasets=new HashSet<String>();
        try (var rows=open(input,"cell","dataset","label")) {
            var header=rows.getHeaderNames();
            if (header.size()<4 || !header.subList(0,3).equals(List.of("cell","dataset","label")))
                throw new IOException("Start with cell, dataset, label, then at least one latent coordinate");
            int dimensions=header.size()-3;
            for (String name : header.subList(3,header.size()))
                if (name.isBlank() || name.equals("count") || name.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Choose nonblank coordinate names other than count");
            try (var data=output(dir,"cells.tsv",header.toArray(String[]::new))) {
                for (var row : rows) {
                    String cell=id(row,"cell");
                    Label label=new Label(id(row,"dataset"),id(row,"label"));
                    if (cells.putIfAbsent(cell,label)!=null)
                        throw new IOException("Duplicate cell at row "+row.getRecordNumber()+". Use globally unique IDs");
                    datasets.add(label.dataset());
                    Centroid center=types.computeIfAbsent(label,k -> new Centroid(dimensions));
                    Object[] values=new Object[header.size()];
                    values[0]=cell;
                    values[1]=label.dataset();
                    values[2]=label.label();
                    for (int j=0;j<dimensions;j++) {
                        String column=header.get(3+j);
                        double x=number(field(row,column),column);
                        values[3+j]=x;
                        center.sum[j]+=x;
                        if (!Double.isFinite(center.sum[j]))
                            throw new IOException("Coordinate sum overflow. Check representation scale");
                    }
                    center.count++;
                    data.printRecord(values);
                }
            }
            if (datasets.size()!=2) throw new IOException("Provide exactly two labeled datasets");
            var names=new ArrayList<>(header);
            names.set(0,"dataset");
            names.set(1,"label");
            names.set(2,"count");
            try (var summary=output(dir,"centroids.tsv",names.toArray(String[]::new))) {
                for (var entry : types.entrySet()) {
                    var group=entry.getKey();
                    var center=entry.getValue();
                    Object[] values=new Object[header.size()];
                    values[0]=group.dataset();
                    values[1]=group.label();
                    values[2]=center.count;
                    for (int j=0;j<dimensions;j++) values[j+3]=center.sum[j]/center.count;
                    summary.printRecord(values);
                }
            }
            manifest.put("dimensions",dimensions);
        }
        manifest.put("cells",cells.size());
        manifest.put("dataset_label_pairs",types.size());
        return cells;
    }

    private static final String SOURCE_SHA256="ef766eb6fb75470b1b36856709037adec27bda8f16e71fa5380731662fca2101";

    private static final String PROVIDER="""
            import hashlib, importlib.metadata as md, os, sys
            from pathlib import Path
            cache = str(Path("cache").resolve())
            os.environ.update(MPLBACKEND="Agg", MPLCONFIGDIR=cache, NUMBA_CACHE_DIR=cache,
                              NUMBA_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
            try:
                import cellhint
                from anndata import AnnData
                import pandas as pd
                import numpy as np
                root = Path(cellhint.__file__).parent
                source = hashlib.sha256(b''.join(p.read_bytes() for p in sorted(root.glob('*.py'))))
                if md.version("cellhint") != "1.0.0" or source.hexdigest() != sys.argv[1]:
                    raise ImportError("CellHint source differs from the 1.0.0 PyPI wheel")
                packages = ["cellhint","anndata","scanpy","numpy","scipy","pandas","scikit-learn","matplotlib"]
                versions = {name: md.version(name) for name in packages}
            except Exception as e:
                print("CellHint environment unavailable.", e, file=sys.stderr)
                sys.exit(3)
            pd.Series(versions, name="version").to_csv("versions.tsv", sep="\\t", index_label="package")
            cells = pd.read_csv("cells.tsv", sep="\\t", dtype=str, na_filter=False)
            meta = cells.iloc[:, :3].set_index("cell")
            coords = cells.iloc[:, 3:].to_numpy(dtype=np.float64)
            data = AnnData(obs=meta, obsm={"embedding": coords})
            alignment = cellhint.harmonize(data, dataset="dataset", cell_type="label", use_rep="embedding")
            if not np.isfinite(alignment.base_distance.dist_mat).all():
                raise ValueError("Nonfinite distances. Inspect the embedding for degeneracy.")
            alignment.relation.to_csv("relation.tsv", sep="\\t", index=False)
            alignment.reannotation.to_csv("reannotation.tsv", sep="\\t", index_label="cell")
            cellhint.treeplot(alignment, show=False, save="tree.png",
                              figsize=(10, max(5, len(alignment.relation)/2)))
            """;

    private static void align(Map<String,String> opts,Path dir,Map<String,Label> cells,
                              Map<String,Object> m,List<String> warnings) throws Exception {
        String python=FollowupSupport.executable(FollowupSupport.required(opts,"python"));
        int seconds=FollowupSupport.integer(opts,"timeout",1800,1,604800);
        Files.writeString(dir.resolve("provider.py"),PROVIDER);
        Path log=dir.resolve("cellhint.log");
        Path cache=Files.createDirectory(dir.resolve("cache"));
        int code=process(List.of(python,"-I","-B","-X","utf8","provider.py",SOURCE_SHA256),log,dir,seconds);
        FollowupSupport.removeTree(cache);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(
                "Install docs/literature/cellhint/requirements.txt and set --python to that interpreter. "+diagnostic(log));
        if (code!=0) throw new IOException("CellHint exited "+code+". "+diagnostic(log));
        for (String name : List.of("relation.tsv","reannotation.tsv","tree.png","versions.tsv")) {
            Path path=dir.resolve(name);
            if (!Files.isRegularFile(path) || Files.size(path)==0)
                throw new IOException("Missing CellHint result "+name+". Check --python");
        }
        try (var image=Files.newInputStream(dir.resolve("tree.png"))) {
            if (!Arrays.equals(image.readNBytes(8),new byte[]{(byte)137,80,78,71,13,10,26,10}))
                throw new IOException("CellHint did not write a PNG. Check Matplotlib");
        }
        m.put("cellhint_source_sha256",SOURCE_SHA256);
        m.put("metric","euclidean");
        int unresolved=0;
        Set<Label> known=new HashSet<>(cells.values());
        Set<Label> found=new HashSet<>();
        Set<String> relations=new HashSet<>();
        try (var rows=open(dir.resolve("relation.tsv"),"relation")) {
            var header=rows.getHeaderNames();
            if (header.size()!=3 || !header.get(1).equals("relation"))
                throw new IOException("Unexpected CellHint relation header");
            for (var row : rows) {
                String link=field(row,"relation");
                if (!Set.of("=","∋","∈").contains(link)) throw new IOException("Unknown CellHint relationship");
                for (int i : new int[]{0,2}) {
                    String name=field(row,header.get(i));
                    if (name.equals("NONE") || name.equals("UNRESOLVED")) { unresolved++; continue; }
                    Label key=new Label(header.get(i),name);
                    if (!known.contains(key)) throw new IOException("Unknown CellHint label");
                    found.add(key);
                }
                if (!relations.add(row.get(0)+" "+link+" "+row.get(2)))
                    throw new IOException("Duplicate CellHint relationship");
            }
        }
        if (!found.equals(known)) throw new IOException("CellHint omitted input labels. Inspect counts and coordinates");
        int unassigned=0;
        try (var rows=open(dir.resolve("reannotation.tsv"),"cell","dataset","cell_type","reannotation","group")) {
            for (var row : rows) {
                Label expected=cells.remove(field(row,"cell"));
                if (!new Label(field(row,"dataset"),field(row,"cell_type")).equals(expected))
                    throw new IOException("CellHint changed or duplicated a cell's original annotation");
                String name=field(row,"reannotation");
                String group=field(row,"group");
                if (!name.equals("UNASSIGNED") && !relations.contains(name))
                    throw new IOException("CellHint returned an unrecognized reannotation");
                if (name.equals("UNASSIGNED") || group.equals("UNASSIGNED")) unassigned++;
            }
        }
        if (!cells.isEmpty()) throw new IOException("Missing cells in CellHint output");
        m.put("relationships",relations.size());
        m.put("unassigned_cells",unassigned);
        warnings.add("Review tree.png and independent marker evidence before adopting inferred labels. "
                + "NONE or UNRESOLVED entries: "+unresolved+". Unassigned cells: "+unassigned+".");
    }
}
