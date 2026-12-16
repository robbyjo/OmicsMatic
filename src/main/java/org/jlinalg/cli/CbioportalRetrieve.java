/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class CbioportalRetrieve {
    static final Set<String> OPTIONS=Set.of("out","study","revision","profiles","genes","max-bytes","source-dir");
    static final String HELP="""
            cbioportal retrieve --study STUDY --revision DATAHUB_COMMIT --out NEW
              [--profiles STABLE_ID[,ID]] [--genes HUGO_OR_ENTREZ[,ID]] [--max-bytes 536870912]
              [--source-dir PREVIOUS_OUTPUT/source]
              With no profiles, retrieve clinical tables, case lists and the selectable profile inventory.
              Selected MAF and gene-matrix rows retain original columns, sample IDs and missing values.
            """;
    private CbioportalRetrieve() {}
    static Set<String> items(Map<String,String> opts,String key) throws IOException {
        Set<String> values=new LinkedHashSet<>();
        if(opts.containsKey(key)) for(String raw:opts.get(key).split(",",-1)) {
            String item=raw.strip();
            if(item.isEmpty()||!values.add(item)) throw new IOException("Blank or repeated --"+key+" item");
        }
        return values;
    }
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String study=FollowupSupport.required(opts,"study"), revision=FollowupSupport.required(opts,"revision");
        var profiles=items(opts,"profiles");var genes=items(opts,"genes");
        if(!genes.isEmpty()&&profiles.isEmpty()) throw new IOException("--genes requires --profiles");
        var source=new CbioportalSource(study,revision,Long.parseLong(opts.getOrDefault("max-bytes","536870912")),dir,
                opts.containsKey("source-dir")?Path.of(opts.get("source-dir")):null);
        String release="https://github.com/cBioPortal/datahub/tree/"+revision+"/public/"+study;
        manifest.put("datahub_release",release);
        var studyMeta=metadata(source.obtain("meta_study.txt"));
        checkStudy(studyMeta,study,"meta_study.txt");
        try(var out=VariantScoreAnalysis.output(dir,"study.tsv","field","value")) {
            for(var entry:studyMeta.entrySet()) out.printRecord(entry.getKey(),entry.getValue());
        }
        var selected=new HashSet<String>();
        var sampleIds=new LinkedHashMap<String,String>();
        boolean samples=false,patients=false;
        Files.createDirectory(dir.resolve("profiles"));
        try(var profileTable=VariantScoreAnalysis.output(dir,"profiles.tsv","stable_id","portal_profile_id","alteration_type","datatype","profile_name","meta_path","raw_path","output_path","rows_read","rows_written");
            var geneTable=VariantScoreAnalysis.output(dir,"gene-matches.tsv","stable_id","requested_gene","matched_rows")) {
            var ids=new HashSet<String>();
            for(String name:source.files.keySet()) {
                if(name.contains("/") || name.equals("meta_study.txt") || !(name.startsWith("meta_")||name.endsWith(".meta"))) continue;
                var meta=metadata(source.obtain(name));
                if(!meta.containsKey("genetic_alteration_type")) continue;
                checkStudy(meta,study,name);
                String type=meta.get("genetic_alteration_type"),datatype=meta.getOrDefault("datatype","");
                String file=meta.get("data_filename");
                if("CLINICAL".equals(type) && ("PATIENT_ATTRIBUTES".equals(datatype)||"SAMPLE_ATTRIBUTES".equals(datatype))) {
                    boolean sample=datatype.equals("SAMPLE_ATTRIBUTES");
                    if(sample?samples:patients) throw new IOException("Multiple clinical files for "+datatype);
                    Path input=source.obtain(CbioportalSource.id(file));
                    CbioportalTables.clinical(input,dir.resolve(sample?"clinical-samples.tsv":"clinical-patients.tsv"),sample,sampleIds);
                    if(sample) samples=true; else patients=true;
                }
                String id=meta.get("stable_id");
                if(id==null || file==null) continue;
                CbioportalSource.id(id);
                if(!ids.add(id)) throw new IOException("Repeated stable_id "+id);
                String portalId=id.startsWith(study+"_")?id:study+"_"+id;
                var aliases=new HashSet<>(List.of(id,portalId));
                aliases.retainAll(profiles);
                if(aliases.size()>1) throw new IOException("Requested two aliases for "+id);
                String output="";
                long[] counts={0,0};
                if(!aliases.isEmpty()) {
                    if (!CbioportalTables.supported(type,datatype))
                        throw new IOException("Unsupported profile "+id+" ("+type+"/"+datatype+"). Choose MAF or a gene matrix");
                    selected.addAll(aliases);
                    var geneCounts=new LinkedHashMap<String,Long>();for(String gene:genes) geneCounts.put(gene,0L);
                    output="profiles/"+id+".tsv";
                    counts=CbioportalTables.profile(source.obtain(CbioportalSource.id(file)),dir.resolve(output),geneCounts);
                    for(var entry:geneCounts.entrySet()) {
                        geneTable.printRecord(id,entry.getKey(),entry.getValue());
                        if(entry.getValue()==0) warnings.add("Profile "+id+" contains no rows for "+entry.getKey()+". Review source identifiers and assay coverage.");
                    }
                }
                profileTable.printRecord(id,portalId,type,datatype,meta.getOrDefault("profile_name",""),name,file,output,
                        output.isEmpty()?"":counts[0],output.isEmpty()?"":counts[1]);
            }
        }
        if(!selected.equals(profiles)) {
            var missing=new LinkedHashSet<>(profiles);missing.removeAll(selected);
            throw new IOException("Unknown profile ID(s) "+missing+". Run retrieve without --profiles and inspect profiles.tsv");
        }
        if(!samples) throw new IOException("Pinned study has no SAMPLE_ATTRIBUTES clinical metadata");
        if(!patients) warnings.add("The pinned study has no patient clinical table. Sample-to-patient links are available in samples.tsv.");
        try(var out=VariantScoreAnalysis.output(dir,"samples.tsv","sample_id","patient_id")) {
            for(var e:sampleIds.entrySet()) out.printRecord(e.getKey(),e.getValue());
        }
        int nCaseLists=0;
        try(var lists=VariantScoreAnalysis.output(dir,"case-lists.tsv","case_list_id","name","category","memberships","source_path");
            var members=VariantScoreAnalysis.output(dir,"case-list-members.tsv","case_list_id","sample_id")) {
            for(String name:source.files.keySet()) if(name.startsWith("case_lists/")&&name.endsWith(".txt")) {
                var meta=metadata(source.obtain(name));checkStudy(meta,study,name);
                String id=meta.get("stable_id"),raw=meta.get("case_list_ids");
                if(id==null||raw==null) throw new IOException("Missing case-list ID or membership in "+name);
                var list=raw.isBlank()?new String[0]:raw.strip().split("\\s+");
                for(String member:list) members.printRecord(id,member);
                lists.printRecord(id,meta.getOrDefault("case_list_name",""),meta.getOrDefault("case_list_category",""),list.length,name);
                nCaseLists++;
            }
        }
        try(var ledger=VariantScoreAnalysis.output(dir,"source-files.tsv","source_path","git_blob_sha1","lfs_oid_sha256","bytes","sha256")) {
            for(var a:source.used.values()) ledger.printRecord(a.path(),a.gitBlob(),a.lfsOid(),a.bytes(),a.sha256());
        }
        manifest.put("study_id",study);manifest.put("revision",revision);manifest.put("samples",sampleIds.size());
        manifest.put("case_lists",nCaseLists);manifest.put("selected_profiles",selected.size());
        manifest.put("verified_bulk_archive_fallbacks",source.archiveFallbacks);
        manifest.put("source_mode",opts.containsKey("source-dir")?"verified local replay":"public pinned DataHub");
    }
    private static void checkStudy(Map<String,String> metadata,String study,String name) throws IOException {
        if(!study.equals(metadata.get("cancer_study_identifier"))) throw new IOException("Unexpected study identifier in "+name);
    }
    static Map<String,String> metadata(Path file) throws IOException {
        var entries=new LinkedHashMap<String,String>();
        try(var in=Files.newBufferedReader(file)) {
            String line;
            while((line=in.readLine())!=null) {
                if(line.isBlank()||line.stripLeading().startsWith("#")) continue;
                int colon=line.indexOf(':');
                if(colon<1) throw new IOException("Malformed DataHub metadata in "+file.getFileName());
                String key=line.substring(0,colon).strip();
                if(entries.put(key,line.substring(colon+1).strip())!=null) throw new IOException("Repeated metadata key "+key+" in "+file.getFileName());
            }
        }
        return entries;
    }
}
