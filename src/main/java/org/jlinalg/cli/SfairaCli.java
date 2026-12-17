/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R020. Sfaira metadata mappings and optional HNOCA atlas selection. */
final class SfairaCli {
    private SfairaCli() {}
    private static final List<String> FIELDS=List.of("assay_sc","assay_differentiation",
            "assay_type_differentiation","bio_sample","cell_line","cell_type","development_stage",
            "disease","ethnicity","gm","id","individual","organ","organism","sex","state_exact",
            "sample_source","source_doi","suspension_type","tech_sample","treatment");
    private static final List<String> TERMS=List.of("assay_sc","cell_line","cell_type","development_stage",
            "disease","ethnicity","organ","organism","sex","suspension_type");
    private static final Set<String> BATCH=Set.of("bio_sample","individual","tech_sample");
    private static final Set<String> DOI=Set.of(
            "10.1038/nature22330",
            "10.1016/j.neuron.2017.07.035",
            "10.1038/s41586-019-1654-9",
            "10.1038/s41593-018-0316-9",
            "10.1016/j.stem.2019.08.002",
            "10.1038/s41586-019-1289-x",
            "10.1016/j.stem.2018.12.015",
            "10.1038/s41592-018-0255-0",
            "10.1016/j.cell.2020.11.017",
            "10.1038/s41586-020-1962-0",
            "10.1038/s41587-020-00763-w",
            "10.1126/science.aaz5626",
            "10.1016/j.stem.2020.02.002",
            "10.1038/s41380-020-0844-z",
            "10.1038/s41591-020-1043-9",
            "10.1016/j.cell.2021.07.003",
            "10.1038/s41467-021-27464-5",
            "10.1016/j.stem.2021.04.006",
            "10.1038/s41593-021-00906-5",
            "10.1038/s41586-022-05279-8",
            "10.1038/s41592-021-01344-8",
            "10.1038/s41586-021-04330-4",
            "10.1016/j.cell.2022.09.010",
            "10.15252/embj.2022111118",
            "10.1038/s41586-021-04358-6",
            "no_doi_quadrato",
            "no_doi_treutlein");
    private static final Set<String> EXCLUDED=Set.of(
            "homosapiens_None_2017_smartseq2_bireyfikri_002_d10_1038_nature22330",
            "homosapiens_None_2020_10x3v2_bhaduriaparna_002_d10_1038_s41586_020_1962_0",
            "homosapiens_brain_2020_quartzseq_sawadatomoyo_001_d10_1038_s41380_020_0844_z",
            "homosapiens_brain_2020_quartzseq_sawadatomoyo_002_d10_1038_s41380_020_0844_z",
            "homosapiens_brain_2020_quartzseq_sawadatomoyo_003_d10_1038_s41380_020_0844_z",
            "homosapiens_brain_2020_quartzseq_sawadatomoyo_004_d10_1038_s41380_020_0844_z",
            "homosapiens_cerebralcortex_2020_10x3v2_khanthemasap_003_d10_1038_s41591_020_1043_9",
            "homosapiens_cerebralcortex_2020_10x3v2_khanthemasap_004_d10_1038_s41591_020_1043_9",
            "homosapiens_arcuatenucleusofhypothalamus_2021_dropseq_huangweikai_004_d10_1016_j_stem_2021_04_006",
            "homosapiens_arcuatenucleusofhypothalamus_2021_dropseq_huangweikai_005_d10_1016_j_stem_2021_04_006",
            "homosapiens_arcuatenucleusofhypothalamus_2021_dropseq_huangweikai_006_d10_1016_j_stem_2021_04_006",
            "homosapiens_arcuatenucleusofhypothalamus_2021_dropseq_huangweikai_007_d10_1016_j_stem_2021_04_006",
            "homosapiens_arcuatenucleusofhypothalamus_2021_dropseq_huangweikai_010_d10_1016_j_stem_2021_04_006",
            "homosapiens_arcuatenucleusofhypothalamus_2021_dropseq_huangweikai_011_d10_1016_j_stem_2021_04_006",
            "homosapiens_arcuatenucleusofhypothalamus_2021_dropseq_huangweikai_012_d10_1016_j_stem_2021_04_006",
            "homosapiens_arcuatenucleusofhypothalamus_2021_dropseq_huangweikai_013_d10_1016_j_stem_2021_04_006",
            "homosapiens_brain_2021_10x3v3_samarasingheranmala_002_d10_1038_s41593_021_00906_5",
            "homosapiens_brain_2021_10x3v3_samarasingheranmala_004_d10_1038_s41593_021_00906_5",
            "homosapiens_brain_2021_10x3v3_samarasingheranmala_006_d10_1038_s41593_021_00906_5",
            "homosapiens_telencephalon_2022_10xscatacseq_uzquianoana_009_d10_1016_j_cell_2022_09_010",
            "homosapiens_telencephalon_2022_singlecelllibraryconstruction_uzquianoana_010_d10_1016_j_cell_2022_09_010",
            "homosapiens_telencephalon_2022_singlecelllibraryconstruction_uzquianoana_011_d10_1016_j_cell_2022_09_010",
            "homosapiens_corticalplate_2022_10x3v3_uzquianoana_014_d10_1016_j_cell_2022_09_010");
    private static final String FLECK="homosapiens_brain_2022_10x3v3_fleckjonassimon_001_d10_1038_s41586_022_05279_8";
    private static final String KANTON="homosapiens_brain_2019_10x3v2_kantonsabina_001_d10_1038_s41586_019_1654_9";
    private static final Map<String,Integer> DAYS=Map.of("Organoid-2M",60,"Organoid-4M",120,"Organoid-1M",30,
            "iPSCs",0,"EB",4,"Neuroectoderm",10,"Neuroepithelium",15);
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    sfaira curate --datasets datasets.tsv --profile standard|hnoca --out NEW
                    Supply id, yaml, obs and loader (ready, kanton or fleck) in each dataset row.
                    Use sfaira single-sample YAML with adjacent <stem>_<field>.tsv class maps.
                    Supply cell in every observation table. HNOCA needs organoid_age_days or a named loader.
                    IDs are regenerated before filtering. Check original IDs and exclusions.
                    No expression edits or live ontology checks. See docs/literature/sfaira.md.
                    SKIP3 restore missing files. FAIL2 check the settings, schema and row details.""");
            return 0;
        }
        try {
            if (!args[0].equals("curate")) throw new IOException("Select curate");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("datasets","out","profile"));
            return VariantScoreAnalysis.execute("sfaira","curate",opt,out,err,
                    (dir,m,w)->execute(opt,dir,m,w));
        } catch(Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See sfaira --help.");
            return 2;
        }
    }

    static String exclusion(String id,String gm,String treatment,int day) {
        if (gm.equals("V337M")) return "gm_V337M";
        if (treatment.equals("Androstanolone") || treatment.equals("Estradiol")) return "treatment";
        if (gm.equals("CHD8_mutant") || gm.equals("SUV_mutant") || gm.equals("ARID1B_mutant")) return "gm_mutant";
        if (id.equals(FLECK) && (day==4 || day==7)) return "fleck_early";
        if (id.equals(KANTON) && (day==0 || day==4)) return "kanton_early";
        return "";
    }

    static int age(String value) throws IOException {
        try {
            int n=Integer.parseInt(value);
            if (n>=0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected nonnegative integer organoid_age_days, found "+value);
    }

    private static Map<?,?> section(Map<?,?> yaml,String name) throws IOException {
        if (yaml.get(name) instanceof Map<?,?> values) return values;
        throw new IOException("Supply a mapping under "+name);
    }

    static String scalar(Map<?,?> map,String key,String fallback) throws IOException {
        Object value=map.get(key);
        if (value==null) return fallback;
        if (value instanceof String s && !s.isBlank()) return s;
        if (value instanceof Number) return value.toString();
        throw new IOException("Provide a nonblank scalar for "+key+" per dataset. Split multi-sample YAML first");
    }

    private static Map<?,?> readYaml(Path file) throws IOException {
        var options=new LoaderOptions();
        options.setAllowDuplicateKeys(false);
        options.setMaxAliasesForCollections(0);
        try (var reader=Files.newBufferedReader(file)) {
            if (new Yaml(new SafeConstructor(options)).load(reader) instanceof Map<?,?> yaml) return yaml;
        }
        throw new IOException("Use sfaira YAML with dataset_wise and dataset_or_observation_wise sections");
    }

    private record Rule(String field,String fixed,List<String> keys,Map<String,String> labels) {
        String value(String id,CSVRecord row,Map<String,String> derived) throws IOException {
            if (keys.isEmpty()) return fixed;
            StringJoiner joined=new StringJoiner("_");
            for (String key:keys) joined.add(derived.containsKey(key)?derived.get(key):SfairaCli.required(row,key));
            return (BATCH.contains(field)?id:"")+joined;
        }
    }

    private static String required(CSVRecord row,String key) throws IOException {
        if (!row.isMapped(key)) throw new IOException("Missing observation column "+key);
        return field(row,key);
    }

    private static class FilesUsed {
        final Map<String,String> files=new LinkedHashMap<>();
        Pin pin(Path p) throws IOException {
            var file=Pin.read(p.toAbsolutePath().normalize());
            String prior=files.putIfAbsent(file.path().toString(),file.sha256());
            if (prior!=null && !prior.equals(file.sha256())) throw new IOException("Input changed "+p);
            return file;
        }
    }

    private static List<Rule> rules(Map<?,?> spec,Path yaml,FilesUsed inputs) throws IOException {
        String file=yaml.getFileName().toString();
        if (!file.endsWith(".yaml") && !file.endsWith(".yml")) throw new IOException("Supply a .yaml or .yml file");
        String stem=file.substring(0,file.lastIndexOf('.'));
        List<Rule> result=new ArrayList<>();
        for (var key:spec.keySet()) {
            String name=String.valueOf(key);
            if (name.endsWith("_obs_key")) name=name.substring(0,name.length()-8);
            if (!FIELDS.contains(name) || name.equals("id")) throw new IOException("Unsupported observation setting "+key);
        }
        for (var name:FIELDS) {
            if (name.equals("id")) continue;
            String source=scalar(spec,name+"_obs_key",null);
            String fixed=scalar(spec,name,"unknown");
            List<String> keys=source==null?List.of():BATCH.contains(name)?List.of(source.split("\\*",-1)):List.of(source);
            if (BATCH.contains(name) && source==null && !fixed.equals("unknown"))
                throw new IOException("Batch field "+name+" needs an observation key");
            Map<String,String> map=new HashMap<>();
            Path p=yaml.resolveSibling(stem+"_"+name+".tsv");
            if (TERMS.contains(name) && !Files.notExists(p)) {
                var pin=inputs.pin(p);
                try (var rows=open(p,"source","target")) {
                    for (var r:rows)
                        if (map.putIfAbsent(field(r,"source"),field(r,"target"))!=null)
                            throw new IOException("Duplicate mapping in "+p);
                    if (map.isEmpty()) throw new IOException("Empty class map "+p);
                }
                pin.check();
            }
            result.add(new Rule(name,fixed,keys,map));
        }
        return result;
    }

    private static Map<String,String> derive(CSVRecord r,String loader) throws IOException {
        if (loader.equals("kanton")) {
            String stage=required(r,"Stage");
            if (!DAYS.containsKey(stage)) throw new IOException("Unknown Kanton stage "+stage);
            String type=r.get("cl_FullLineage");
            if (type.isEmpty()) type=r.get("cl_LineComp");
            return Map.of("organoid_age_days",DAYS.get(stage).toString(),"celltype",type.isEmpty()?"unknown":type);
        }
        if (loader.equals("fleck")) {
            String[] p=required(r,"sample").split("_",-1);
            if (p.length<2) throw new IOException("Expected a Fleck sample with a day in its second field");
            return Map.of("organoid_age_days",p[1],"age",p[1],
                    "celltype",required(r,"lineage")+"-"+required(r,"stage_manual"));
        }
        return Map.of();
    }

    private static void execute(Map<String,String> opt,Path dir,Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String profile=FollowupSupport.required(opt,"profile");
        if (!Set.of("hnoca","standard").contains(profile)) throw new IOException("Use hnoca or standard");
        boolean atlas=profile.equals("hnoca");
        FilesUsed inputs=new FilesUsed();
        var catalog=inputs.pin(Path.of(FollowupSupport.required(opt,"datasets")));
        Path base=catalog.path().getParent();
        var columns=new ArrayList<>(List.of("cell","obs_names_original","organoid_age_days"));
        columns.addAll(FIELDS);
        for (String term:TERMS) columns.add(term+"_original");
        columns.addAll(List.of("publication","doi","batch"));
        Set<String> ids=new HashSet<>();
        int kept=0,removed=0,skipped=0;
        Map<String,Integer> unmapped=new TreeMap<>();
        try (var list=open(catalog.path(),"id","yaml","obs","loader");
             var table=VariantScoreAnalysis.output(dir,"observations.tsv",columns.toArray(String[]::new));
             var audit=VariantScoreAnalysis.output(dir,"excluded.tsv","id","cell","obs_names_original","reason");
             var summary=VariantScoreAnalysis.output(dir,"datasets.tsv","id","status","observations","retained")) {
            for (var entry:list) {
                String id=field(entry,"id"),loader=field(entry,"loader");
                if (!ids.add(id)) throw new IOException("Duplicate dataset "+id);
                if (!Set.of("ready","kanton","fleck").contains(loader))
                    throw new IOException("Select ready, kanton or fleck");
                if (atlas && EXCLUDED.contains(id)) {
                    summary.printRecord(id,"excluded_id","","");
                    skipped++;
                    continue;
                }
                var yaml=inputs.pin(base.resolve(field(entry,"yaml")));
                var settings=readYaml(yaml.path());
                yaml.check();
                var info=section(settings,"dataset_wise");
                String journal=scalar(info,"doi_journal","unknown"),preprint=scalar(info,"doi_preprint","unknown");
                String doi=journal.equals("unknown")?preprint:journal;
                if (atlas && !DOI.contains(journal) && !DOI.contains(preprint)) {
                    if (doi.equals("unknown")) throw new IOException("Missing HNOCA selection DOI for "+id);
                    summary.printRecord(id,"outside_doi_selection","","");
                    skipped++;
                    continue;
                }
                if (loader.equals("kanton") && !id.equals(KANTON) || loader.equals("fleck") && !id.equals(FLECK))
                    throw new IOException("Check loader against the original dataset id for "+id);
                String publication=scalar(info,"author","unknown").split(",",-1)[0]+", "+scalar(info,"year","unknown");
                List<Rule> rules=rules(section(settings,"dataset_or_observation_wise"),yaml.path(),inputs);
                var source=inputs.pin(base.resolve(field(entry,"obs")));
                int count=0,before=kept;
                Set<String> barcodes=new HashSet<>();
                try (var rows=open(source.path(),"cell")) {
                    for (var row:rows) {
                        String original=field(row,"cell");
                        if (!barcodes.add(original)) throw new IOException("Duplicate cell "+original+" in "+id);
                        String cell=id+"_"+(++count);
                        Map<String,String> derived=derive(row,loader);
                        String rawDay=derived.get("organoid_age_days");
                        if (rawDay==null && row.isMapped("organoid_age_days")) rawDay=field(row,"organoid_age_days");
                        if (rawDay==null && atlas) throw new IOException("Supply organoid_age_days for "+id);
                        int day=rawDay==null?-1:age(rawDay);
                        Map<String,String> values=new HashMap<>();
                        values.put("id",id);
                        for (var rule:rules) {
                            String v=rule.value(id,row,derived);
                            if (TERMS.contains(rule.field())) {
                                values.put(rule.field()+"_original",v);
                                if (!rule.labels().isEmpty() && !rule.labels().containsKey(v)
                                        && !v.equals("unknown") && !v.startsWith("custom_"))
                                    unmapped.merge(id+"/"+rule.field(),1,Integer::sum);
                            }
                            values.put(rule.field(),rule.labels().getOrDefault(v,v));
                        }
                        String reason=atlas?exclusion(id,values.get("gm"),values.get("treatment"),day):"";
                        if (!reason.isEmpty()) {
                            audit.printRecord(id,cell,original,reason);
                            removed++;
                            continue;
                        }
                        values.put("cell",cell);
                        values.put("obs_names_original",original);
                        values.put("organoid_age_days",day<0?"":Integer.toString(day));
                        values.put("batch",String.join("---",id,values.get("bio_sample"),values.get("tech_sample")));
                        values.put("publication",publication);
                        values.put("doi",doi);
                        table.printRecord(columns.stream().map(values::get).toArray());
                        kept++;
                    }
                }
                source.check();
                if (count==0) throw new IOException("Empty observation table for "+id);
                summary.printRecord(id,"processed",count,kept-before);
            }
        }
        catalog.check();
        if (kept==0) throw new IOException("No retained cells. Check dataset IDs, selection DOIs and metadata");
        manifest.put("profile",profile);
        manifest.put("retained",kept);
        manifest.put("excluded_cells",removed);
        manifest.put("excluded_datasets",skipped);
        manifest.put("unmapped_values_by_field",unmapped);
        manifest.put("input_sha256",inputs.files);
        warnings.add("Review standard labels against your ontology release. This command uses local class maps only.");
        if (!unmapped.isEmpty()) warnings.add("Some labels have no match in the provided maps. Inspect unmapped_values_by_field and original columns.");
        if (skipped+removed>0) warnings.add("Excluded "+skipped+" datasets and "+removed+
                " cells from processed datasets. Review datasets.tsv and excluded.tsv before joining.");
        if (atlas) warnings.add("Selection uses the supplied dataset subset. Check cohort completeness before interpreting atlas summaries.");
    }
}
