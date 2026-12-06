/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Relocate standard CellProfiler output settings in the private text pipeline, preserving scientific settings. */
final class CellProfilerOutputPaths {
    private CellProfilerOutputPaths() { }
    static List<Map<String,String>> prepare(Path pipeline,Path exports) throws IOException {
        var changes=new ArrayList<Map<String,String>>();
        var dirs=new LinkedHashMap<String,String>();
        String text=Files.readString(pipeline), module="";
        boolean independentPaths=text.lines().anyMatch(line->line.startsWith("LoadData:[") || line.startsWith("LoadImages:["));
        var rewritten=new StringBuilder(text.length());
        for (String full:text.split("(?<=\n)",-1)) {
            String line=full.stripTrailing();
            if (line.equals("HasImagePlaneDetails:True")) {
                changes.add(Map.of("module","Pipeline","setting","HasImagePlaneDetails","original","True","staged","False"));
                rewritten.append("HasImagePlaneDetails:False").append(full.substring(line.length()));
                continue;
            }
            if (!line.isEmpty() && !Character.isWhitespace(line.charAt(0))) {
                int marker=line.indexOf(":[");module=marker<0?"":line.substring(0,marker);
            }
            int colon=line.indexOf(':');
            if (!module.isEmpty() && line.startsWith("    ") && colon>4) {
                String label=line.substring(4,colon).strip(), original=line.substring(colon+1);
                String replacement=relocate(module,label,original,exports,dirs,independentPaths);
                if (!original.equals(replacement)) {
                    changes.add(Map.of("module",module,"setting",label,"original",original,"staged",replacement));
                    full=line.substring(0,colon+1)+replacement+full.substring(line.length());
                }
            }
            rewritten.append(full);
        }
        if (!changes.isEmpty()) Files.writeString(pipeline,rewritten);
        return changes;
    }

    private static String relocate(String module,String label,String value,Path exports,Map<String,String> dirs,boolean independentPaths) throws IOException {
        String key=label.toLowerCase(Locale.ROOT);
        if (module.equals("CreateBatchFiles") && key.equals("output folder path") && !value.isBlank())
            return exports.toAbsolutePath().toString().replace('\\','/');
        if (module.equals("SaveImages") && key.equals("base image folder") &&
                (value.startsWith("Elsewhere...") || external(value.substring(value.indexOf('|')+1))))
            return "Default Input Folder|";
        if (key.equals("output file location") || key.equals("output folder") || key.equals("output directory")) {
            String decoded=value.replaceAll("(?i)\\\\x7c","|");
            int bar=decoded.indexOf('|');
            String mode=bar<0?"":decoded.substring(0,bar), sub=bar<0?decoded:decoded.substring(bar+1);
            if (mode.equals("Elsewhere...") || external(sub) || (independentPaths && mode.equals("Same folder as image"))) {
                String mapped=dirs.computeIfAbsent(sub,k->"relocated-"+(dirs.size()+1));
                return "Default Output Folder sub-folder|"+mapped;
            }
            if (bar>=0 && !Set.of("Default Output Folder","Default Output Folder sub-folder",
                    "Default Input Folder","Default Input Folder sub-folder","Same folder as image").contains(mode))
                throw new IOException("Unrecognized "+module+" output destination "+value+
                        ". Select the default output folder or a staged image folder in the project.");
            if (bar<0 && !value.isBlank()) throw new IOException("Unrecognized "+module+" output folder: "+value);
        }
        boolean exporter=module.startsWith("Export") || module.startsWith("Save");
        if (exporter && (key.equals("file name") || key.contains("file name prefix") || key.contains("single file name")
                || key.equals("output file name") || key.equals("filename prefix")) && external(value)) {
            throw new IOException("External output filename in "+module+": "+value+
                    ". Use a relative filename and choose an output directory in the pipeline.");
        }
        return value;
    }

    private static boolean external(String value) {
        String folder=value.replaceAll("(?i)\\\\x5c","/").replace('\\','/');
        return folder.startsWith("/") || folder.startsWith("~") || folder.matches("^[A-Za-z]:.*") ||
                folder.contains("://") || Arrays.asList(folder.split("/",-1)).contains("..");
    }
}
