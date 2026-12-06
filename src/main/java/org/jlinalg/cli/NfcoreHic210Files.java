/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Portable exact original input/output access after complete engine verification. */
final class NfcoreHic210Files {
    final NfcoreEngineBundle.Verified verified;final Path attempt;final NextflowCapture.Snapshot capture;final Map<?,?> outputs;final String producer;
    NfcoreHic210Files(NfcoreEngineBundle.Verified verified)throws IOException{this.verified=verified;attempt=verified.attempt();capture=NextflowCapture.decode(json(attempt.resolve("capture.json"),67108864),new NextflowCapture.Limits(1000000,1000000000000L,1000000000000L));outputs=object(object(json(attempt.resolve("outputs.json"),67108864)).get("members"));producer=text(object(json(attempt.resolve("session.json"),67108864)).get("producer_root"));}
    NextflowCapture.Item input(String relative)throws IOException{member(relative);for(var root:capture.roots()){String prefix=root.key()+"/"+root.leaf();if(relative.equals(prefix)||relative.startsWith(prefix+"/")){var item=root.items().get(relative.equals(prefix)?"":relative.substring(prefix.length()+1));if(item!=null)return item;break;}}throw new IOException("Missing exact captured Hi-C input: "+relative);}
    Path blob(Pin expected)throws IOException{Path p=attempt.resolve("objects").resolve(expected.sha256());if(!pin(p,expected.bytes(),()->{}).equals(expected))throw new IOException("Changed complete Hi-C blob");return p;}
    Path inputFile(String relative)throws IOException{var item=input("r0/materialized/"+member(relative));if(!item.kind().equals("file"))throw new IOException("Missing original Hi-C input file");return blob(item.original().pin());}
    Path output(String name)throws IOException{member(name);if(!outputs.containsKey(name))throw new IOException("Missing complete-cohort original Hi-C output: "+name);var row=object(outputs.get(name));if(!"file".equals(row.get("kind")))throw new IOException("Original Hi-C output is not a file: "+name);return blob(fingerprint(row.get("pin"),1000000000000L));}
    static final String CONDA_DECLARATION = "conda-environment-set.json";
    static final int MAXIMUM_DECLARATION_BYTES = 67108864;

    Map<?,?> condaDeclaration() throws IOException {
        return object(json(inputFile(CONDA_DECLARATION), MAXIMUM_DECLARATION_BYTES));
    }

    Map<String,Object> materialization(Map<?,?> index,NfcoreHic210Request.Request r,String adapterProducer)throws IOException{
        keys(index,"schema_version","files","directories");integer(index.get("schema_version"),1,1);if(!producer.equals(adapterProducer+"/engine")||capture.roots().size()!=1||!capture.aliases().equals(Map.of("bundle","r0/materialized","workflow","r0/materialized/upstream")))throw new IOException("Original Hi-C single-root cohort/source binding differs");var expected=object(index.get("files"));var found=new HashSet<String>();var dirs=new HashSet<String>();
        for(var entry:capture.roots().get(0).items().entrySet()){String name=entry.getKey();var item=entry.getValue();if(item.kind().equals("directory")){dirs.add(name);continue;}if(!item.kind().equals("file"))throw new IOException("Linked/nonregular Hi-C materialization member");var row=object(expected.get(name));keys(row,"pin","mode");if(!fingerprint(row.get("pin"),1000000000000L).equals(item.original().pin())||integer(row.get("mode"),0,0777)!=item.mode())throw new IOException("Original Hi-C capture/materialization differs: "+name);found.add(name);}
        if(!found.equals(expected.keySet())||!dirs.equals(new HashSet<>(strings(index.get("directories")))))throw new IOException("Incomplete Hi-C materialization census");
        for(var entry:NfcoreHic210Profile.sourceFiles().entrySet()){var item=input("r0/materialized/upstream/"+entry.getKey());if(!item.original().pin().equals(fingerprint(entry.getValue(),67108864))||item.mode()!=(Boolean.TRUE.equals(entry.getValue().get("executable"))?0755:0644))throw new IOException("Original Hi-C source bytes/Git mode differ: "+entry.getKey());}
        var layout = org.jlinalg.workflow.NfcoreInputBindings.plan(producer, adapterProducer+"/materialized");
        String sheet = NfcoreHic210Prepare.samplesheet(r, layout);
        String overlay = r.conda()
            ? NfcoreHic210Conda.parse(condaDeclaration(), r).overlay(r.executorCpus(), r.executorMemory())
            : NfcoreHic210Profile.overlay(producer, layout.capturedRoot(), r.executorCpus(), r.executorMemory());
        if (!utf8(bytes(inputFile("samplesheet.csv"),67108864)).equals(sheet)
                || !utf8(bytes(inputFile("config/nfcore_custom.config"),1048576)).equals(NfcoreHic210Prepare.EXTERNAL)
                || !utf8(bytes(inputFile("upstream/runtime/host.config"),1048576)).equals(overlay))
            throw new IOException("Complete Hi-C sample/reference/runtime path bindings differ");
        String published=utf8(bytes(output("samplesheet/samplesheet.valid.csv"),67108864)).replace("\r\n","\n");String expectedSheet=sheet.replace("sample,fastq_1,fastq_2\n","sample,single_end,fastq_1,fastq_2\n");var lines=new StringBuilder("sample,single_end,fastq_1,fastq_2\n");for(var read:NfcoreHic210Prepare.reads(r))lines.append(read.sample()).append(",False,").append(layout.captured(read.firstRelative())).append(',').append(layout.captured(read.secondRelative())).append('\n');if(!published.equals(lines.toString()))throw new IOException("Original source changed or omitted a declared sample/technical library");
        if (r.conda()) {
            var pin = input("r0/materialized/"+CONDA_DECLARATION).original().pin();
            return Map.of("source_files",126, "source_git_executable_files",17,
                    "execution_backend","conda", "environment_set",pin,
                    "samples",r.samples().size(), "technical_libraries",NfcoreHic210Prepare.reads(r).size(),
                    "reference_assembly_label",r.assemblyLabel(), "reference_assembly_independently_certified",false,
                    "identifiers_repaired",false);
        }
        for(var entry:NfcoreHic210Profile.images().entrySet()){Pin p=fingerprint(object(entry.getValue()).get("pin"),5000000000L);if(!input("r0/materialized/images/"+p.sha256()+".sif").original().pin().equals(p))throw new IOException("Original source image differs: "+entry.getKey());}
        return Map.of("source_files",126,"source_git_executable_files",17,"source_images",14,"source_aliases",30,"samples",r.samples().size(),"technical_libraries",NfcoreHic210Prepare.reads(r).size(),"reference_assembly_label",r.assemblyLabel(),"reference_assembly_independently_certified",false,"identifiers_repaired",false);
    }
}
