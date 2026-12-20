/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.phylogeny.NewickTree;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/** Reconciles terminal stock products to the submitted genome identifiers. */
final class GtdbTkResults {
    private GtdbTkResults() { }

    static Map<String,String> genomes(Path dir,String suffix) throws IOException {
        if (!Files.isDirectory(dir)) throw new VariantScoreAnalysis.Unavailable("Restore the directory of assembled genome FASTAs and supply --genomes");
        Map<String,String> ids=new LinkedHashMap<>();
        try (var stream=Files.list(dir)) {
            for (Path file:stream.sorted().toList()) {
                String name=file.getFileName().toString();
                if (!Files.isRegularFile(file) || !name.endsWith(suffix)) continue;
                String id=name.substring(0,name.length()-suffix.length());
                if (id.endsWith(".")) id=id.substring(0,id.length()-1);
                if (id.isBlank() || id.matches(".*[\\s,;():\\[\\]].*") || ids.containsKey(id))
                    throw new IOException("Invalid or duplicate genome identifier from "+name+". Use unique FASTA basenames without whitespace or Newick delimiters");
                try (var reader=FollowupSupport.textReader(file)) {
                    String line=reader.readLine();
                    if (line==null || !line.startsWith(">") || line.substring(1).isBlank()) throw new IOException("Expected a nonempty genome FASTA header in "+file);
                }
                ids.put(id,FollowupSupport.hash(file));
            }
        }
        if (ids.isEmpty()) throw new VariantScoreAnalysis.Unavailable("No genome FASTA matches --extension "+suffix+" in "+dir);
        return ids;
    }

    private static void copy(Path source,Path work,List<String> products) throws IOException {
        Files.copy(source,work.resolve(source.getFileName())); products.add(source.getFileName().toString());
    }

    static void publish(boolean classify,String version,String domain,Path raw,Path work,Set<String> requested,
                        Map<String,Object> manifest,List<String> warnings) throws IOException {
        String ar=version.startsWith("1.")?"ar122":"ar53";
        Set<String> observed=new TreeSet<>(), omitted=new TreeSet<>();
        List<String> products=new ArrayList<>();
        for (String sub:List.of("identify","align","align/intermediate_results")) {
            Path dir=raw.resolve(sub);
            if (!Files.isDirectory(dir)) continue;
            try (var files=Files.list(dir)) {
                for (Path p:files.sorted().toList()) {
                    String n=p.getFileName().toString();
                    if (!Files.isRegularFile(p) || !n.startsWith("gtdbtk.") || !(n.endsWith(".filtered.tsv") || n.endsWith(".failed.tsv") || n.endsWith(".failed_genomes.tsv"))) continue;
                    try (var lines=Files.lines(p)) {
                        lines.map(l->l.split("\\t",2)[0]).filter(requested::contains).forEach(omitted::add);
                    }
                    copy(p,work,products);
                }
            }
        }
        if (classify) {
            var reports=new ArrayList<Path>();
            for (String tag:List.of("bac120",ar)) {
                Path p=raw.resolve("classify/gtdbtk."+tag+".summary.tsv");
                if (!Files.isRegularFile(p)) continue;
                for (String id:GtdbTkSummary.validateSummary(p)) {
                    if (!requested.contains(id) || !observed.add(id)) throw new IOException("Unexpected or repeated stock genome ID: "+id);
                }
                reports.add(p);
            }
            Set<String> unreported=new TreeSet<>(requested); unreported.removeAll(observed); unreported.removeAll(omitted);
            if (!unreported.isEmpty()) throw new IOException("GTDB-Tk exited zero but omitted genome IDs from all classification and failure reports: "+
                    String.join(", ",unreported)+". Inspect upstream.log and retry");
            if (observed.isEmpty()) throw new VariantScoreAnalysis.Unavailable("All submitted genomes were filtered or failed. Inspect upstream.log and the assembly inputs");
            for (Path p:reports) copy(p,work,products);
        } else {
            String tag=domain.equals("archaea")?ar:"bac120";
            Path tree=raw.resolve("infer/gtdbtk."+tag+".decorated.tree");
            if (!Files.isRegularFile(tree) || Files.size(tree)==0) throw new IOException("GTDB-Tk returned zero without the completed "+tag+" decorated tree. Inspect upstream.log");
            var treeData=NewickTree.parse(Files.readString(tree));
            observed.addAll(treeData.leafNodes().keySet()); observed.retainAll(requested);
            if (observed.isEmpty()) throw new IOException("The inferred tree contains none of the submitted genome IDs. Inspect the domain, outgroup and filtering reports");
            manifest.put("tree_tips",treeData.leafNodes().size());
            copy(tree,work,products);
            Path table=tree.resolveSibling(tree.getFileName()+"-table");
            if (Files.isRegularFile(table)) copy(table,work,products);
            for (String ext:List.of(".fasta",".fasta.gz")) {
                Path p=raw.resolve("align/gtdbtk."+tag+".user_msa"+ext);
                if (Files.isRegularFile(p)) copy(p,work,products);
            }
        }
        Set<String> missing=new TreeSet<>(requested); missing.removeAll(observed);
        if (!missing.isEmpty()) warnings.add(missing.size()+" submitted genome(s) absent from the selected "+(classify?"summaries":"domain tree")+
                ". See genome-status.tsv, domain assignment, upstream.log and filtering reports.");
        var rows=new ArrayList<String>(); rows.add("genome\tstatus");
        for (String id:new TreeSet<>(requested)) rows.add(id+"\t"+(observed.contains(id)?"reported":omitted.contains(id)?"stock_filtered_or_failed":"outside_reported_domain_or_filtered"));
        Files.write(work.resolve("genome-status.tsv"),rows);
        manifest.put("submitted_genomes",requested.size()); manifest.put("reported_genomes",observed.size()); manifest.put("stock_products",products);
    }
}
