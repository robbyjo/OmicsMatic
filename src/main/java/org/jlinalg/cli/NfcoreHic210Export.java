/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete selected original Cooler arrays using the selected original Cooler runtime; no fitting. */
final class NfcoreHic210Export {
    private NfcoreHic210Export(){ }
    static final String URI="https://depot.galaxyproject.org/singularity/cooler:0.8.11--pyh3252c3a_0";
    static Map<String,Object> request(NfcoreHic210Files files,NfcoreHic210Request.Request r)throws IOException{
        var maps=new ArrayList<Map<String,Object>>();for(var sample:r.samples())for(long size:NfcoreHic210Request.mapResolutions(r)){Path blob=files.output("contact_maps/cool/"+sample.id()+"."+size+"_balanced.cool");maps.add(Map.of("sample",sample.id(),"bin_size",size,"file",files.producer+"/attempts/"+files.attempt.getFileName()+"/objects/"+blob.getFileName()));}
        return Map.of("schema_version",1,"maps",maps,"maximum_bins",r.auditLimits().maximumBins(),"maximum_pixels",r.auditLimits().maximumPixels());
    }
    static void run(Path root,Path attempt,NfcoreHic210Request.Request r,NfcoreHic210Files files,NextflowRecipe.Request recipe,NextflowProcess.Check integrity)throws IOException{
        Files.write(attempt.resolve("export_cooler.py"), NfcoreHic210Profile.resource("export_cooler.py",NfcoreHic210Profile.EXPORTER),
                    StandardOpenOption.CREATE_NEW);
        writeJson(attempt.resolve("export-request.json"),request(files,r));
        List<String> command;
        Map<String,String> env;
        NextflowProcess.Check guard;
        if (r.conda()) {
            String prefix = NfcoreHic210Conda.parse(files.condaDeclaration(),r).coolerPrefix();
            command = condaCommand(prefix,attempt.toString());
            env = condaEnvironment(prefix);
            writeJson(attempt.resolve("export-environment.json"), env);
            guard = integrity;
        } else {
            Path admission = Files.createDirectory(attempt.resolve("export-runtime"));
            var runtime = new NfcoreContainerSet(Path.of(r.containerHome()),root.resolve("image-set.json"),admission,
                recipe.process(),NfcoreHic210Profile.RESOURCE+"IMAGES.json",NfcoreHic210Profile.IMAGES);
            var images = object(object(json(root.resolve("image-set.json"),1048576)).get("images"));
            command = apptainerCommand(r.containerHome(),root.toString(),text(images.get(URI)),attempt.toString());
            env = runtime.environment();
            guard = () -> { runtime.verify(); integrity.verify(); };
        }
        NfcoreProcess.executeSession(command,env,attempt.resolve("export-process"),attempt,root,recipe.process(),guard,
            () -> { if (Thread.currentThread().isInterrupted()) throw new java.util.concurrent.CancellationException("Hi-C full array export interrupted"); });
        guard.verify();
    }

    static Map<String,String> condaEnvironment(String prefix) {
        return Map.of("PYTHONNOUSERSITE","1", "PYTHONDONTWRITEBYTECODE","1", "PATH",prefix+"/bin:/usr/bin:/bin");
    }

    static List<String> condaCommand(String prefix,String attempt) {
        return List.of(prefix+"/bin/python", attempt+"/export_cooler.py", attempt+"/export-request.json", attempt+"/native-export");
    }

    private static List<String> apptainerCommand(String home,String producer,String image,String attempt) {
        return List.of(home+"/bin/apptainer","exec","--userns","--no-home","--pid","--cleanenv","-B",producer+":"+producer,image,
                       "python",attempt+"/export_cooler.py",attempt+"/export-request.json",attempt+"/native-export");
    }
    static void verifyRequest(Path attempt,NfcoreHic210Files files,NfcoreHic210Request.Request r)throws IOException{
        if(!pin(attempt.resolve("export_cooler.py"),1048576,()->{}).equals(NfcoreHic210Profile.EXPORTER)||!utf8(bytes(attempt.resolve("export-request.json"),4194304)).equals(NextflowJson.json(request(files,r))+"\n"))throw new IOException("Original source map/whole-array export code or bindings differ");var process=object(json(attempt.resolve("export-process/process.json"),67108864));if(!"completed-process-only".equals(process.get("status"))||integer(process.get("exit_code"),0,255)!=0||!list(process.get("owned_live_after_cleanup")).isEmpty())throw new IOException("Original whole-array export process was not successfully complete");
        if(!files.producer.endsWith("/engine")) throw new IOException("Invalid original Hi-C producer binding");
        String producer=files.producer.substring(0,files.producer.length()-7);
        String originalAttempt=producer+"/attempts/"+attempt.getFileName();
        List<String> wanted;
        if (r.conda()) {
            String prefix = NfcoreHic210Conda.parse(files.condaDeclaration(),r).coolerPrefix();
            var environment = object(json(attempt.resolve("export-environment.json"),1048576));
            if (!environment.equals(condaEnvironment(prefix)))
                throw new IOException("Saved Cooler export environment differs from the declared Conda prefix");
            var engineProcess = object(json(files.attempt.resolve("process/process.json"),67108864));
            var engineCommand = strings(engineProcess.get("command"));
            // Engine replay already binds these first seven arguments to the request's process limits.
            var guarded = new ArrayList<>(engineCommand.subList(0,7));
            guarded.addAll(condaCommand(prefix,originalAttempt));
            var launch = object(json(attempt.resolve("export-process/launch.json"),67108864));
            if (!guarded.equals(process.get("command")) || !guarded.equals(launch.get("command"))
                    || !engineProcess.get("limits").equals(process.get("limits"))
                    || !engineProcess.get("limits").equals(launch.get("limits"))
                    || !originalAttempt.equals(process.get("working_directory")) || !producer.equals(process.get("workspace_root"))
                    || integer(launch.get("owned_launcher_pid"),1,Long.MAX_VALUE) != integer(process.get("owned_launcher_pid"),1,Long.MAX_VALUE))
                throw new IOException("Saved Conda Cooler invocation, launch, resource limits or working directory differs");
            return;
        } else {
            Pin image = fingerprint(object(NfcoreHic210Profile.images().get(URI)).get("pin"),5000000000L);
            wanted = apptainerCommand(r.containerHome(),producer,producer+"/materialized/images/"+image.sha256()+".sif",originalAttempt);
        }
        var command = strings(process.get("command"));
        if (command.size()<wanted.size() || !command.subList(command.size()-wanted.size(),command.size()).equals(wanted))
            throw new IOException("Original complete array-export command/runtime/source binding differs");
    }
}
