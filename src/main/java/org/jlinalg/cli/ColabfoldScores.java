/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.FileSystems;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Pattern;

/** Inspect recorded ColabFold models without loading model weights or pickle files. */
final class ColabfoldScores {
    static final String HELP="  colabfold scores --results DIRECTORY|RESULT.zip [--job PREFIX] [--rank-by auto|plddt|ptm|iptm|multimer] --out NEW\n";
    static final Set<String> OPTIONS=Set.of("results","job","rank-by");
    private static final Set<String> METRICS=Set.of("auto","plddt","ptm","iptm","multimer");
    private static final Pattern MODEL=Pattern.compile("(.+)_(scores|unrelaxed|relaxed)_rank_(\\d+)_(.+)_model_(\\d+)_seed_(\\d+)\\.(json|pdb)");
    private record Id(String job,int rank,String type,int model,int seed) { }
    private static final class Fileset {
        final Id id;
        Path scores,pdb,relaxed;
        Fileset(Id id) { this.id=id; }
    }
    private record Result(Id id,String axes,int length,Double mean,Double ptm,Double iptm,Double maxPae,
                          boolean pae,String metric,Double score) { }
    private record Writers(BufferedWriter models,BufferedWriter residues,BufferedWriter blocks) { }
    private ColabfoldScores() { }

    static Map<String,Object> run(Map<String,String> opts,Path out) throws IOException {
        Path source=Path.of(FollowupSupport.required(opts,"results")).toAbsolutePath().normalize();
        if (!Files.exists(source)) throw new NoSuchFileException("Restore the ColabFold results directory or original result ZIP: "+source);
        if (opts.containsKey("rank-by") && !METRICS.contains(opts.get("rank-by"))) throw new IOException("Unknown --rank-by: "+opts.get("rank-by"));
        List<String> warnings=new ArrayList<>();
        Map<String,Integer> jobs=new TreeMap<>();
        Map<String,String> inputs=new LinkedHashMap<>();
        try (var models=Files.newBufferedWriter(out.resolve("models.tsv"));
             var residues=Files.newBufferedWriter(out.resolve("residues.tsv"));
             var blocks=Files.newBufferedWriter(out.resolve("pae-blocks.tsv"))) {
            String identity="job\trecorded_rank\tmodel_type\tmodel\tseed\t";
            models.write(identity+"chain_axis\tresidues\tmean_plddt\tptm\tiptm\treported_max_pae\tpae_available\trank_by\treconstructed_score\tobserved_position\tpossible_rank_min\tpossible_rank_max\tcomparison\n");
            residues.write(identity+"position\tchain\tchain_position\tplddt\n");
            blocks.write(identity+"scope\talignment_chain\tevaluated_chain\tpairs\tmean_pae\tmax_pae\n");
            var output=new Writers(models,residues,blocks);
            if (Files.isDirectory(source)) {
                inspect(source,"",opts,output,jobs,warnings,inputs);
                try (var entries=Files.list(source)) {
                    for (Path zip:entries.filter(p->p.getFileName().toString().endsWith(".result.zip")).sorted().toList()) {
                        readZip(zip,opts,output,jobs,warnings,inputs);
                    }
                }
            } else readZip(source,opts,output,jobs,warnings,inputs);
        }
        if (jobs.isEmpty()) throw new IOException("No matching ranked ColabFold score JSON or PDB. Restore the result files and verify --job.");
        return Map.of("jobs",jobs,"input_sha256",inputs,"warnings",warnings,"rank_score_scale","0 to 100");
    }

    private static void readZip(Path zip,Map<String,String> opts,Writers out,Map<String,Integer> jobs,
                                List<String> warnings,Map<String,String> inputs) throws IOException {
        try (var fs=FileSystems.newFileSystem(zip,Map.of())) {
            inspect(fs.getPath("/"),zip.getFileName()+"!/",opts,out,jobs,warnings,inputs);
        }
    }

    private static void inspect(Path dir,String origin,Map<String,String> opts,Writers out,Map<String,Integer> jobs,
                                List<String> warnings,Map<String,String> inputs) throws IOException {
        Map<String,Map<Integer,Fileset>> groups=new TreeMap<>();
        try (var it=Files.list(dir)) {
            for (Path file:it.sorted().toList()) {
                String name=file.getFileName().toString();
                var m=MODEL.matcher(name);
                if (!m.matches() || opts.containsKey("job") && !opts.get("job").equals(m.group(1))) continue;
                boolean scores=m.group(2).equals("scores");
                if (scores!=m.group(7).equals("json")) throw new IOException("Unexpected result file extension: "+name);
                var id=new Id(m.group(1),ColabfoldScoresData.positive(m.group(3),"recorded rank"),m.group(4),
                    ColabfoldScoresData.positive(m.group(5),"model number"),Integer.parseInt(m.group(6)));
                var group=groups.computeIfAbsent(id.job(),k->new TreeMap<>());
                Fileset files=group.computeIfAbsent(id.rank(),k->new Fileset(id));
                if (!files.id.equals(id)) throw new IOException("Conflicting model identities for "+id.job()+" rank "+id.rank());
                switch (m.group(2)) {
                    case "scores" -> files.scores=unique(files.scores,file);
                    case "unrelaxed" -> files.pdb=unique(files.pdb,file);
                    default -> files.relaxed=unique(files.relaxed,file);
                }
            }
        }
        if (groups.isEmpty()) return;
        Map<String,String> localInputs=new LinkedHashMap<>();
        Path configPath=dir.resolve("config.json");
        JsonObject config=new JsonObject();
        if (Files.exists(configPath)) {
            localInputs.put("config.json",FollowupSupport.hash(configPath));
            try (var reader=Files.newBufferedReader(configPath)) { config=JsonParser.parseReader(reader).getAsJsonObject(); }
        }
        if (config.has("version") && !config.get("version").getAsString().equals("1.5.5"))
            warnings.add("The saved configuration reports ColabFold "+config.get("version").getAsString()+". Score reconstruction uses 1.5.5 conventions.");
        String chosen=opts.get("rank-by");
        if (chosen==null) chosen=config.has("rank_by")?config.get("rank_by").getAsString():"auto";
        if (!METRICS.contains(chosen)) throw new IOException("Unsupported ColabFold rank_by: "+chosen);
        Map<String,ColabfoldScoresData.Axes> axesByJob=new HashMap<>();
        for (var group:groups.entrySet()) {
            String job=group.getKey();
            Path alignment=dir.resolve(job+".a3m");
            ColabfoldScoresData.Axes axes=null;
            if (Files.exists(alignment)) {
                localInputs.put(alignment.getFileName().toString(),FollowupSupport.hash(alignment));
                axes=ColabfoldScoresData.a3m(alignment);
            }
            for (var f:group.getValue().values()) {
                Path structure=f.pdb!=null?f.pdb:f.relaxed;
                if (structure==null) continue;
                localInputs.put(structure.getFileName().toString(),FollowupSupport.hash(structure));
                var p=ColabfoldScoresData.pdb(structure);
                if (axes!=null && !axes.chains().equals(p.chains())) throw new IOException("Conflicting chain partitions for "+job+": "+structure);
                if (axes==null) axes=p;
            }
            axesByJob.put(job,axes);
        }
        boolean anyComplex=axesByJob.values().stream().anyMatch(a->a!=null && a.chains().size()>1);
        boolean allKnown=axesByJob.values().stream().allMatch(a->a!=null);
        if (chosen.equals("auto")) warnings.add("The auto setting uses the complex flag across the supplied jobs. A saved config.json records the original resolved rank_by for a mixed or partial batch.");
        if (opts.containsKey("rank-by") && config.has("rank_by") && !chosen.equals(config.get("rank_by").getAsString()))
            warnings.add("Selected --rank-by differs from saved rank_by="+config.get("rank_by").getAsString()+". Recorded filenames retain the original ranks.");
        for (var group:groups.entrySet()) {
            String job=group.getKey();
            if (jobs.putIfAbsent(job,group.getValue().size())!=null) throw new IOException("Duplicate loose or archived job "+job+"; select one results source");
            var seen=new java.util.HashSet<String>();
            List<Result> results=new ArrayList<>();
            var axes=axesByJob.get(job);
            if (axes==null) warnings.add(job+": no chain-length header or ranked PDB. Chain-specific coordinates and PAE blocks are unavailable.");
            if (group.getValue().values().stream().map(f->f.id.type()).distinct().count()!=1)
                throw new IOException("Multiple model families in one ranked job: "+job);
            if (config.has("num_models") && config.has("num_seeds")) {
                long requested=(long)config.get("num_models").getAsInt()*config.get("num_seeds").getAsInt();
                if (requested>group.getValue().size()) warnings.add(job+": "+group.getValue().size()+" ranked models are present out of "+requested+" requested. Early stopping and a partial export can both reduce this count.");
            }
            int length=0;
            for (Fileset f:group.getValue().values()) {
                Id id=f.id;
                if (!seen.add(id.type()+"_model_"+id.model()+"_seed_"+id.seed())) throw new IOException("Duplicate model/seed across ranks in "+job);
                if (config.has("model_type") && !config.get("model_type").getAsString().equals(id.type()))
                    throw new IOException("Saved model_type disagrees with "+id);
                String metric=chosen;
                if (!id.type().contains("ptm") && !id.type().contains("multimer")) metric="plddt";
                else if (metric.equals("auto")) metric=anyComplex?"multimer":(allKnown?"plddt":"unknown");
                String originAxis=axes==null?"unknown":axes.source();
                if (f.scores==null) {
                    warnings.add(job+" rank "+id.rank()+": score JSON is missing.");
                    results.add(new Result(id,originAxis,axes==null?0:axes.length(),null,null,null,null,false,metric,null));
                    continue;
                }
                localInputs.put(f.scores.getFileName().toString(),FollowupSupport.hash(f.scores));
                var s=ColabfoldScoresData.read(f.scores,axes);
                if (length!=0 && length!=s.plddt().size()) throw new IOException("Different residue counts across ranks for "+job);
                length=s.plddt().size();
                writeDetail(id,s,axes,out);
                Double score=metric(metric,s);
                if (score==null) warnings.add(job+" rank "+id.rank()+": "+metric+" score cannot be reconstructed from the supplied data.");
                results.add(new Result(id,originAxis,length,s.meanPlddt(),s.ptm(),s.iptm(),s.maxPae(),s.global()!=null,metric,score));
            }
            if (group.getValue().keySet().stream().mapToInt(Integer::intValue).max().orElseThrow()!=results.size())
                warnings.add(job+": recorded ranks are incomplete. Rank bounds compare only models represented in the input.");
            writeRanks(results,out.models(),warnings);
        }
        for (var item:localInputs.entrySet()) {
            if (!FollowupSupport.hash(dir.resolve(item.getKey())).equals(item.getValue()))
                throw new IOException("Input changed during score processing: "+item.getKey());
            inputs.put(origin+item.getKey(),item.getValue());
        }
    }

    private static Path unique(Path previous,Path file) throws IOException {
        if (previous!=null) throw new IOException("Duplicate files for the same model and rank: "+previous+", "+file);
        return file;
    }
    private static Double metric(String name,ColabfoldScoresData.Score r) {
        return switch (name) {
            case "plddt" -> r.meanPlddt();
            case "ptm" -> r.ptm()==null?null:100*r.ptm();
            case "iptm" -> r.iptm()==null?null:100*r.iptm();
            case "multimer" -> r.iptm()==null || r.ptm()==null?null:80*r.iptm()+20*r.ptm();
            default -> null;
        };
    }

    private static void writeDetail(Id id,ColabfoldScoresData.Score s,ColabfoldScoresData.Axes axes,Writers out) throws IOException {
        int chain=0;
        for (int i=0;i<s.plddt().size();i++) {
            ColabfoldScoresData.Chain c=null;
            if (axes!=null) {
                if (i==axes.chains().get(chain).end()) chain++;
                c=axes.chains().get(chain);
            }
            row(out.residues(),id,i+1,c==null?null:c.name(),c==null?null:i+2-c.start(),s.plddt().get(i));
        }
        if (s.global()==null) return;
        block(out.blocks(),id,"whole","","",s.global());
        if (axes==null) return;
        for (int i=0;i<axes.chains().size();i++) for (int j=0;j<axes.chains().size();j++)
            block(out.blocks(),id,"chain_pair",axes.chains().get(i).name(),axes.chains().get(j).name(),s.pairs()[i][j]);
    }

    private static void block(BufferedWriter writer,Id id,String scope,String frame,String evaluated,ColabfoldScoresData.Block b) throws IOException {
        row(writer,id,scope,frame,evaluated,b.cells(),b.mean(),b.maximum());
    }
    private static void writeRanks(List<Result> results,BufferedWriter writer,List<String> warnings) throws IOException {
        List<Result> ordered=results.stream().sorted(Comparator.comparingInt(m->m.id().rank())).toList();
        for (int i=0;i<ordered.size();i++) {
            Result m=ordered.get(i);
            int lo=1,hi=1;
            String match="metric_unavailable";
            if (m.score()!=null) {
                // Rounding two scalar inputs to 0.01 can move their weighted 0-100 metric by 0.5.
                double error=m.metric().equals("plddt")?0.005:0.5;
                for (Result n:ordered) {
                    if (m==n) continue;
                    if (n.score()==null) { hi++; continue; }
                    if (n.score()-m.score()>2*error+1e-5) lo++;
                    if (m.score()-n.score()<=2*error+1e-5) hi++;
                }
                match=i+1<lo || i+1>hi?"different":(lo==hi?"agrees":"rounding_or_missing_ambiguous");
                if (match.equals("different")) warnings.add(m.id().job()+" rank "+m.id().rank()+": recorded order differs from the selected score beyond JSON rounding.");
            }
            row(writer,m.id(),m.axes(),m.length()==0?null:m.length(),m.mean(),m.ptm(),m.iptm(),m.maxPae(),
                m.pae(),m.metric(),m.score(),i+1,m.score()==null?null:lo,m.score()==null?null:hi,match);
        }
    }

    private static void row(BufferedWriter out,Id id,Object... rest) throws IOException {
        var fields=new String[5+rest.length];
        fields[0]=id.job();fields[1]=Integer.toString(id.rank());fields[2]=id.type();fields[3]=Integer.toString(id.model());fields[4]=Integer.toString(id.seed());
        for (int i=0;i<rest.length;i++) fields[5+i]=rest[i]==null?"":rest[i].toString();
        FollowupSupport.row(out,fields);
    }
}
