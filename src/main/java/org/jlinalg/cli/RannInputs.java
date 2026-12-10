/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class RannInputs {
    private RannInputs() {}
    record Matrix(List<String> axes, List<String> ids, double[][] points) {}

    static Matrix read(Path path) throws IOException {
        try (BufferedReader in = Files.newBufferedReader(path)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty coordinate file: " + path);
            String[] names = header.split("\\t", -1);
            if (names.length < 2 || !names[0].equals("id"))
                throw new IOException("Expected id followed by numeric coordinate columns in " + path);
            Set<String> uniqueNames = new HashSet<>();
            for (String name : names)
                if (name.isBlank() || !uniqueNames.add(name)) throw new IOException("Blank or duplicate header in " + path);
            List<String> axes = List.copyOf(Arrays.asList(names).subList(1, names.length));
            List<String> ids = new ArrayList<>();
            Set<String> uniqueIds = new HashSet<>();
            List<double[]> points = new ArrayList<>();
            String line;
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\\t", -1);
                int row = points.size() + 2;
                if (fields.length != names.length || fields[0].isBlank() || !uniqueIds.add(fields[0]))
                    throw new IOException("Wrong field count, empty ID or duplicate ID in " + path + " row " + row);
                double[] coord = new double[axes.size()];
                for (int d = 0; d < coord.length; d++) {
                    try {
                        coord[d] = Double.parseDouble(fields[d+1]);
                        if (!Double.isFinite(coord[d])) throw new NumberFormatException();
                        if (coord[d] == 0) coord[d] = 0; // Signed zero has one Euclidean position.
                    } catch (NumberFormatException ex) {
                        throw new IOException("Expected a finite coordinate at " + path + " row " + row + ", column " + names[d+1]);
                    }
                }
                points.add(coord);
                ids.add(fields[0]);
            }
            if (points.isEmpty()) throw new IOException("No points in " + path);
            return new Matrix(axes, List.copyOf(ids), points.toArray(double[][]::new));
        }
    }

    private record Point(double[] coordinates) {
        @Override public int hashCode() { return Arrays.hashCode(coordinates); }
        @Override public boolean equals(Object other) {
            return other instanceof Point p && Arrays.equals(coordinates, p.coordinates);
        }
    }

    static void checkBdCoordinates(Matrix data) throws IOException {
        Set<Point> seen = new HashSet<>();
        for (int i = 0; i < data.points().length; i++) {
            if (!seen.add(new Point(data.points()[i])))
                throw new IOException("The BD tree cannot safely build repeated coordinates at " + data.ids().get(i)
                        + ". Use --treetype kd to retain every data point.");
        }
    }
}
