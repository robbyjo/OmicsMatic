/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original API refit and byte agreement, with explicit source convergence admission. */
final class HicProNormalization {
    private HicProNormalization(){ }
    static final String WORKER="normalization_diagnostic.py";
    static byte[] worker()throws IOException{
        try(var input=HicProNormalization.class.getResourceAsStream(HicProRuntime.RESOURCE+WORKER)){
            if(input==null)throw new IOException("Packaged complete original ICE API diagnostic is missing");byte[] data=input.readNBytes(1048577);if(data.length>1048576)throw new IOException("ICE diagnostic resource exceeds capacity");return data;
        }
    }
    static boolean validateReport(Map<?,?> report,HicProRequest.Science science)throws IOException{
        keys(report,"schema_version","original_iced_version","converged","source_break_iteration","source_last_logged_iteration","source_last_logged_bias_change","max_iterations","epsilon","filter_low_count_fraction","filter_high_count_fraction","base","remove_all_zeros_loci","original_api_replay","independent_native_ICE_refit");
        integer(report.get("schema_version"),1,1);integer(report.get("base"),1,1);
        if(!"0.5.10".equals(report.get("original_iced_version"))||!Boolean.TRUE.equals(report.get("remove_all_zeros_loci"))||!Boolean.TRUE.equals(report.get("original_api_replay"))||!Boolean.FALSE.equals(report.get("independent_native_ICE_refit"))||!Long.toString(science.maxIterations()).equals(report.get("max_iterations"))||!science.epsilon().equals(report.get("epsilon"))||!science.lowCount().equals(report.get("filter_low_count_fraction"))||!science.highCount().equals(report.get("filter_high_count_fraction")))throw new IOException("Original ICE diagnostic/request/source profile differs");
        if(!(report.get("converged")instanceof Boolean converged))throw new IOException("Missing explicit original ICE convergence flag");
        if(converged){long iteration=integer(report.get("source_break_iteration"),1,science.maxIterations()-1);if(report.get("source_last_logged_iteration")!=null&&integer(report.get("source_last_logged_iteration"),1,science.maxIterations()-1)!=iteration-1)throw new IOException("Original ICE break and iteration log differ");}
        else if(report.get("source_break_iteration")!=null)throw new IOException("Nonconverged source ICE declares a break");
        return converged;
    }
    static void validateLog(Path stdout,Map<?,?> report,HicProRequest.Science science,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        Long broken=null,last=null;String change=null;int headers=0;try(var lines=new HicProIo.Lines(stdout,capacity,false,cancellation)){
            String row;while((row=lines.next())!=null){if(row.equals("Matrix is triangular superior")){headers++;continue;}
                if(row.matches("break at iteration [0-9]+")){if(broken!=null)throw new IOException("Repeated original ICE break diagnostic");broken=Long.parseLong(row.substring("break at iteration ".length()));}
                else if(row.matches("ICE at iteration [0-9]+ .+")){String[] pieces=row.split(" ",5);long iteration=Long.parseLong(pieces[3]);if(broken!=null||last!=null&&iteration!=last+1||last==null&&iteration!=1)throw new IOException("Incomplete/out-of-order original ICE iteration log");last=iteration;change=pieces[4];}
                else throw new IOException("Unqualified original ICE diagnostic line; preserve source stdout without repair");
            }
        }
        if(headers!=1||!Objects.equals(broken!=null,report.get("converged")))throw new IOException("Original ICE convergence report/log differs");
        if(broken==null){if(science.maxIterations()==1?last!=null:last==null||last!=science.maxIterations()-1)throw new IOException("Original ICE exhaustion log is incomplete");}else if(last==null?broken!=1:broken!=last+1)throw new IOException("Original ICE convergence break follows an incomplete iteration log");
        if(!NextflowJson.json(broken).equals(NextflowJson.json(report.get("source_break_iteration")))||!NextflowJson.json(last).equals(NextflowJson.json(report.get("source_last_logged_iteration")))||!Objects.equals(change,report.get("source_last_logged_bias_change")))throw new IOException("Original ICE exact saved iteration diagnostics differ");
    }
    static List<Map<String,Object>> replay(HicProRuntime.Context runtime,HicProOriginalFiles original,List<String> samples,HicProRequest.Science science,HicProRequest.Capacity capacity,NextflowProcess.Limits limits,Path newDirectory,Path owned,NextflowProcess.Check integrity,Runnable cancellation)throws IOException{
        Files.createDirectory(newDirectory);Path worker=newDirectory.resolve(WORKER);Files.write(worker,worker(),StandardOpenOption.CREATE_NEW);Pin workerPin=pin(worker,1048576,cancellation);var reports=new ArrayList<Map<String,Object>>();NextflowProcess.Check workerIntegrity=()->{integrity.verify();if(!workerPin.equals(pin(worker,1048576,cancellation)))throw new IOException("Packaged original ICE API diagnostic changed during execution");};
        for(String sample:samples)for(int resolution:science.bins()){
            String raw="hic_results/matrix/"+sample+"/raw/"+resolution+"/"+sample+"_"+resolution+".matrix",iced="hic_results/matrix/"+sample+"/iced/"+resolution+"/"+sample+"_"+resolution+"_iced.matrix";Path directory=Files.createDirectory(newDirectory.resolve(sample+"-"+resolution)),target=directory.resolve("original-refit.matrix"),report=directory.resolve("convergence.json");
            var command=List.of(runtime.python().toString(),worker.toString(),original.file(raw).toString(),target.toString(),report.toString(),science.lowCount(),science.highCount(),Long.toString(science.maxIterations()),science.epsilon());
            var process=NfcoreProcess.executeSession(command,runtime.environment(science.cpus()),directory.resolve("process"),directory,owned,limits,workerIntegrity,cancellation);
            if(process.exitCode()!=0||!process.ownedLiveAfterCleanup().isEmpty())throw new IOException("Complete original ICE API diagnostic did not finish cleanly");
            if(!pin(target,capacity.fileBytes(),cancellation).equals(pin(original.file(iced),capacity.fileBytes(),cancellation))||!pin(Path.of(target+".biases"),capacity.fileBytes(),cancellation).equals(pin(original.file(iced+".biases"),capacity.fileBytes(),cancellation)))throw new IOException("Full original ICE API refit bytes differ; preserve both complete outputs without changing thresholds or expected values");
            var metadata=object(json(report,1048576));validateLog(process.stdout(),metadata,science,capacity,cancellation);boolean converged=validateReport(metadata,science);reports.add(Map.of("sample",sample,"resolution",resolution,"original_matrix_and_bias_bytes_equal",true,"converged",converged,"normalization_reportable",converged,"diagnostic_directory",newDirectory.relativize(directory).toString().replace('\\','/')));
        }
        writeJson(newDirectory.resolve("SUMMARY.json"),Map.of("original_api_replays",reports,"all_converged",reports.stream().allMatch(r->Boolean.TRUE.equals(r.get("converged"))),"independent_native_ICE_refit",false));return reports;
    }
}
