/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Run the packaged command once for every possible omission from the public EUR roster. */
public final class LeaveOneOut {
    private LeaveOneOut() {}

    public static void main(String[] args) throws Exception {
        Path folder = Files.createDirectory(Path.of("sensitivity"));
        var people = Files.readAllLines(Path.of("panel.fam"));
        List<String> ids = new ArrayList<>();
        for (String row : people) {
            String[] fields = row.split(" ");
            ids.add(fields[0]+" "+fields[1]);
        }
        if (ids.size() != 633 || new HashSet<>(ids).size() != 633) throw new IOException("Unexpected roster");
        for (int i=0; i<ids.size(); i++) {
            var selected = new ArrayList<>(ids);
            selected.remove(i);
            Path keep = folder.resolve("set-"+i+".keep");
            Files.write(keep,selected,StandardOpenOption.CREATE_NEW);
            var cmd = new ArrayList<>(List.of(args));
            cmd.addAll(List.of("--keep",keep.toString(),"--out",folder.resolve("run-"+i).toString()));
            try (var bytes = new ByteArrayOutputStream(); var log = new PrintStream(bytes)) {
                int status = PlinkClumpCli.run(cmd.toArray(String[]::new),log,log);
                if (status != 0) throw new IOException("Selection "+i+" failed with "+status+" "+bytes);
            }
        }
        System.out.println("Checked "+ids.size()+" selections");
    }
}
