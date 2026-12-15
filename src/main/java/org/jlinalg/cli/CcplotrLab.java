/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.HexFormat;

/** D65 sRGB and CIELAB transforms used by colorspace in circlize::colorRamp2. */
record CcplotrLab(double lightness, double a, double b) {
    private static final double EPSILON = 216.0 / 24389;
    private static final double KAPPA = 24389.0 / 27;
    private static final double WHITE_X = 0.95047, WHITE_Z = 1.08883;

    static CcplotrLab from(String hex) {
        int rgb = Integer.parseInt(hex.substring(1), 16);
        double r = linear(rgb >> 16), g = linear((rgb >> 8) & 255), b = linear(rgb & 255);
        double x = (.412453*r + .357580*g + .180423*b) / WHITE_X;
        double y = .212671*r + .715160*g + .072169*b;
        double z = (.019334*r + .119193*g + .950227*b) / WHITE_Z;
        double fy = curve(y);
        return new CcplotrLab(116*fy - 16, 500*(curve(x) - fy), 200*(fy - curve(z)));
    }

    private static double linear(int byteValue) {
        double c = byteValue / 255.;
        return c > .03928 ? Math.pow((c + .055) / 1.055, 2.4) : c / 12.92;
    }
    private static double curve(double x) {
        return x > EPSILON ? Math.cbrt(x) : (KAPPA*x + 16) / 116;
    }
    private static double inverse(double f) {
        double cube = f*f*f;
        return cube > EPSILON ? cube : (116*f - 16) / KAPPA;
    }
    private static byte channel(double x) {
        double c = x > .00304 ? 1.055*Math.pow(x, 1/2.4) - .055 : 12.92*x;
        return (byte)Math.round(255 * Math.max(0, Math.min(1, c)));
    }

    String interpolate(CcplotrLab other, double fraction) {
        double l = lightness + fraction * (other.lightness - lightness);
        double ca = a + fraction * (other.a - a), cb = b + fraction * (other.b - b);
        double fy = (l + 16) / 116;
        double x = WHITE_X * inverse(fy + ca/500), y = inverse(fy), z = WHITE_Z * inverse(fy - cb/200);
        var format = HexFormat.of().withUpperCase();
        return "#" + format.toHexDigits(channel(3.240479*x - 1.537150*y - .498535*z))
                + format.toHexDigits(channel(-.969256*x + 1.875992*y + .041556*z))
                + format.toHexDigits(channel(.055648*x - .204043*y + 1.057311*z));
    }
}
