/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class BallgownInputs {
    private BallgownInputs() {}
    record Sample(String id, Path directory) {}

    static List<Sample> samples(Path manifest) throws IOException {
        Path absolute = manifest.toAbsolutePath().normalize();
        List<Sample> samples = new ArrayList<>();
        Set<String> ids = new HashSet<>();
        Set<Path> dirs = new HashSet<>();
        try (BufferedReader input = Files.newBufferedReader(absolute)) {
            if (!"sample\tdirectory".equals(input.readLine()))
                throw new IOException("Expected sample and directory as the two TSV headers");
            String line;
            while ((line = input.readLine()) != null) {
                String[] fields = line.split("\t",-1);
                if (fields.length != 2 || fields[0].isBlank() || fields[1].isBlank()
                        || fields[0].chars().anyMatch(Character::isISOControl))
                    throw new IOException("Invalid sample manifest row " + (samples.size()+2));
                if (!ids.add(fields[0])) throw new IOException("Duplicate sample label " + fields[0]);
                Path dir = absolute.getParent().resolve(fields[1]).toRealPath();
                if (!Files.isDirectory(dir) || !dirs.add(dir))
                    throw new IOException("Expected a unique sample directory: " + dir);
                samples.add(new Sample(fields[0],dir));
            }
        }
        if (samples.isEmpty()) throw new IOException("Supply at least one sample directory");
        return List.copyOf(samples);
    }
}
