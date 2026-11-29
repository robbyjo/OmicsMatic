/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Exact setup assets only. Export never installs, downloads, binds or executes an analysis. */
final class HicProSetup {
    private HicProSetup(){ }
    static void exportInto(Path directory,Runnable cancellation)throws IOException{
        NextflowFiles.directory(directory);var lock=HicProRuntime.lock();var files=new TreeMap<String,Object>();
        for(String name:List.of("LOCK.json","LICENSE-HiC-Pro.txt","original-config-hicpro.txt","bind_runtime.py","SETUP.md","request-example.json")){
            try(var input=HicProSetup.class.getResourceAsStream(HicProRuntime.RESOURCE+name)){
                if(input==null)throw new IOException("Missing exact packaged HiC-Pro setup asset: "+name);byte[] data=input.readNBytes(1048577);if(data.length>1048576)throw new IOException("Complete setup asset exceeds capacity");Path target=directory.resolve(name);Files.write(target,data,StandardOpenOption.CREATE_NEW);files.put(name,pin(target,1048576,cancellation));
            }
        }
        for(String family:List.of("dependencies","build-helpers")){
            var lines=new StringBuilder("@EXPLICIT\n");var packages=object(object(lock.get("conda_packages")).get(family));for(String name:new TreeSet<>(packages.keySet().stream().map(Object::toString).toList())){String url=text(object(packages.get(name)).get("url"));if(!url.startsWith("https://conda.anaconda.org/")||url.chars().anyMatch(c->c<33||c==127))throw new IOException("Invalid exact locked package URL");lines.append(url).append('\n');}String name=family.toUpperCase(Locale.ROOT).replace('-','_')+".explicit";Path target=directory.resolve(name);Files.writeString(target,lines,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);files.put(name,pin(target,1048576,cancellation));
        }
        writeJson(directory.resolve("SETUP-MANIFEST.json"),Map.of("schema_version",1,"kind","ORIGINAL_HICPRO_SETUP_ASSETS_ONLY","files",files,"runtime_lock",HicProRuntime.LOCK_PIN,"software_downloaded_or_installed",false,"analysis_executed",false,"old_reports_refreshed",false));
    }
}
