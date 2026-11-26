//==========================================================================
//  AIDA Detector description implementation
//--------------------------------------------------------------------------
// Copyright (C) Organisation europeenne pour la Recherche nucleaire (CERN)
// All rights reserved.
//
// For the licensing terms see $DD4hepINSTALL/LICENSE.
// For the list of contributors see $DD4hepINSTALL/doc/CREDITS.
//
//==========================================================================
#ifndef DDDETECTORS_ELLIPTOCONEHELPERS_H
#define DDDETECTORS_ELLIPTOCONEHELPERS_H 1

#include "DDDetectors/OtherDetectorHelpers.h"

#include "DD4hep/Printout.h"
#include "DD4hep/Shapes.h"

#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Helpers of EllipToCone_Mask_o1_v01 and EllipToCone_Beampipe_o1_v01. The drivers keep all the logic of their cylinder
// counterparts (crossing types and angles come from ODH, in OtherDetectorHelpers.h; hierarchy, transformations and
// placements are in the drivers). This header only turns vertices requested by the driver into solids; it knows nothing
// about crossing angles or the volume hierarchy.
namespace ECH { // EllipToConeHelpers

using Vertex = dd4hep::TessellatedSolid::Vertex;

// Section types: either the legacy central shape made of general trapezoids ("GeneralTraps"), or a crossing role of
// ODH with the suffix "Ell" ("CenterEll", "PunchedCenterEll", "UpstreamClippedFrontEll", ...), built as one tessellated
// solid per section.
typedef enum {
  kGeneralTraps = 0, // nSect general trapezoids (EightPointSolid, the G4GenericTrap of DD4hep), one per sector;
                     // on the z-axis only
  kEll = 1,          // tessellated elliptical cone, crossing role in crossType
} EShapeType;

static EShapeType getShapeType(std::string const& type, ODH::ECrossType& crossType) {

  if (type == "GeneralTraps") {
    crossType = ODH::kCenter;
    return kGeneralTraps;
  }

  const std::string suffix = "Ell";
  if (type.size() <= suffix.size() || type.compare(type.size() - suffix.size(), suffix.size(), suffix) != 0) {
    throw std::runtime_error("Unknown Shape Type for this geometry: '" + type +
                             "' (expected GeneralTraps or a crossing type with the suffix 'Ell')");
  }
  crossType = ODH::getCrossType(type.substr(0, type.size() - suffix.size()));
  return kEll;
}

// General trapezoids.
// The vertices are points of the ellipse at fixed polar angles phi_i = 2 pi i / nSect. Every radial face of a sector is
// then a plane through the z-axis, so a wall sector lies exactly inside the tube sector of the same index, which is
// what allows the tube to be the mother of the wall without any boolean solid.
// The price: an edge at fixed polar angle is not a straight line of the cone when a/b changes along z, so the sectors
// lie slightly inside the true cone in the middle of the section (the end faces are exact).

// Point of the ellipse with semi-axes (a, b) at polar angle phi.
inline std::pair<double, double> ellipsePoint(double a, double b, double phi) {
  const double c = std::cos(phi), s = std::sin(phi);
  const double r = 1. / std::sqrt(c * c / (a * a) + s * s / (b * b));
  return {r * c, r * s};
}

// The wall: nSect hollow sectors between the inner (aMin, bMin) and the outer (aMax, bMax) ellipses, at -zHalf (1) and
// +zHalf (2). Vertex layout as in G4GenericTrap: 4 vertices at -zHalf, then 4 at +zHalf, clockwise in the xy-plane.
inline std::vector<dd4hep::Solid> constructGeneralTrapsWall(const std::string& solidName, double zHalf, int nSect,
                                                            double aMin1, double bMin1, double aMax1, double bMax1,
                                                            double aMin2, double bMin2, double aMax2, double bMax2) {
  std::vector<dd4hep::Solid> sectors(nSect);
  for (int i = 0; i < nSect; ++i) {
    const double phiCur = (2. * M_PI / nSect) * i;
    const double phiNxt = (2. * M_PI / nSect) * (i + 1);
    auto curIn1 = ellipsePoint(aMin1, bMin1, phiCur), nxtIn1 = ellipsePoint(aMin1, bMin1, phiNxt);
    auto curOut1 = ellipsePoint(aMax1, bMax1, phiCur), nxtOut1 = ellipsePoint(aMax1, bMax1, phiNxt);
    auto curIn2 = ellipsePoint(aMin2, bMin2, phiCur), nxtIn2 = ellipsePoint(aMin2, bMin2, phiNxt);
    auto curOut2 = ellipsePoint(aMax2, bMax2, phiCur), nxtOut2 = ellipsePoint(aMax2, bMax2, phiNxt);

    // clockwise: next inner, next outer, current outer, current inner
    double v[16] = {nxtIn1.first, nxtIn1.second, nxtOut1.first, nxtOut1.second,
                    curOut1.first, curOut1.second, curIn1.first, curIn1.second,
                    nxtIn2.first, nxtIn2.second, nxtOut2.first, nxtOut2.second,
                    curOut2.first, curOut2.second, curIn2.first, curIn2.second};

    sectors[i] = dd4hep::EightPointSolid(solidName + "_" + std::to_string(i), zHalf, v);
  }
  return sectors;
}

// The tube (including vacuum and wall): nSect solid sectors of the outer ellipse (aMax, bMax). The vertex on the
// z-axis is repeated, which makes the end faces triangles.
inline std::vector<dd4hep::Solid> constructGeneralTrapsTube(const std::string& solidName, double zHalf, int nSect,
                                                            double aMax1, double bMax1, double aMax2, double bMax2) {
  std::vector<dd4hep::Solid> sectors(nSect);
  for (int i = 0; i < nSect; ++i) {
    const double phiCur = (2. * M_PI / nSect) * i;
    const double phiNxt = (2. * M_PI / nSect) * (i + 1);
    auto cur1 = ellipsePoint(aMax1, bMax1, phiCur), nxt1 = ellipsePoint(aMax1, bMax1, phiNxt);
    auto cur2 = ellipsePoint(aMax2, bMax2, phiCur), nxt2 = ellipsePoint(aMax2, bMax2, phiNxt);

    // clockwise: next outer, current outer, axis, axis (the outer face is the one of the wall sector)
    double v[16] = {nxt1.first, nxt1.second, cur1.first, cur1.second, 0., 0., 0., 0.,
                    nxt2.first, nxt2.second, cur2.first, cur2.second, 0., 0., 0., 0.};

    sectors[i] = dd4hep::EightPointSolid(solidName + "_" + std::to_string(i), zHalf, v);
  }
  return sectors;
}

// Tessellated elliptical cones.
// The cone is described by its generators: the straight lines from (a1 cos t, b1 sin t, -L) to (a2 cos t, b2 sin t, +L),
// t = parameter of the ellipse, t_i = phi1 + (phi2 - phi1) i / nSect. A face made of two triangles between two
// neighbouring generators lies on the cone exactly where the generators are, and the same diagonal is used for the solid
// cone and the hollow one, so the outer surface of a wall coincides with the one of its tube.
// The polar angle of (a cos t, b sin t) is atan2(b sin t, a cos t), generally different from t when a != b.

inline bool isFullCircle(double phi1, double phi2) { return std::abs((phi2 - phi1) - 2. * M_PI) < 1.e-9; }

// The end ring of a cone: its generators, first mapped by the transformation T (frame of the cone -> frame of the
// driver) and then intersected with the plane given by planePoint and planeNormal (in the frame of the driver; the
// normal does not need to be a unit vector). A plane z = const together with T = identity gives a flat end face of the
// cone; a tilted plane gives a clipped one; with T = the placement of a hole in its mother and the end planes of the
// mother, a hole that ends exactly in the end faces of its mother. L only sets the two points defining each generator.
// The ring has nSect vertices for a full circle, nSect + 1 otherwise.
inline std::vector<Vertex> generatorRing(double a1, double b1, double a2, double b2, double L, int nSect, double phi1,
                                         double phi2, const dd4hep::Transform3D& T, const dd4hep::Position& planePoint,
                                         const dd4hep::Position& planeNormal) {
  using ROOT::Math::XYZPoint;

  const int nRing = isFullCircle(phi1, phi2) ? nSect : nSect + 1;
  std::vector<Vertex> ring;
  ring.reserve(nRing);

  for (int i = 0; i < nRing; ++i) {
    const double t = phi1 + (phi2 - phi1) * i / nSect;
    const XYZPoint p0 = T(XYZPoint(a1 * std::cos(t), b1 * std::sin(t), -L));
    const XYZPoint p1 = T(XYZPoint(a2 * std::cos(t), b2 * std::sin(t), +L));

    const double dx = p1.x() - p0.x(), dy = p1.y() - p0.y(), dz = p1.z() - p0.z();
    const double denom = dx * planeNormal.x() + dy * planeNormal.y() + dz * planeNormal.z();
    if (std::abs(denom) < 1.e-12)
      throw std::runtime_error("EllipToConeHelpers: a generator of the cone is parallel to the end plane");

    const double s = ((planePoint.x() - p0.x()) * planeNormal.x() + (planePoint.y() - p0.y()) * planeNormal.y() +
                      (planePoint.z() - p0.z()) * planeNormal.z()) /
                     denom;
    ring.push_back(Vertex(p0.x() + s * dx, p0.y() + s * dy, p0.z() + s * dz));
  }
  return ring;
}

// The point where the axis of the cone (the generator with a = b = 0) meets an end plane: the centre of that end face
// of a solid cone.
inline Vertex axisPoint(double L, const dd4hep::Transform3D& T, const dd4hep::Position& planePoint,
                        const dd4hep::Position& planeNormal) {
  return generatorRing(0., 0., 0., 0., L, 1, 0., 2. * M_PI, T, planePoint, planeNormal)[0];
}

// The tessellated cone from its end rings: outer1 (start) and outer2 (end) of the outer surface, inner1 and inner2 of
// the inner surface (normals towards the axis). If inner1 is empty the cone is solid (inner semi-axes = 0): the end
// faces are then fans to axis1 and axis2, the centres of the end faces. For a phi range smaller than a full circle the two
// cut faces at phi1 and phi2 close the solid (each is a quadrilateral made of two triangles).
inline dd4hep::Solid constructTessSolid(const std::string& solidName, const std::vector<Vertex>& outer1,
                                        const std::vector<Vertex>& outer2, const std::vector<Vertex>& inner1,
                                        const std::vector<Vertex>& inner2, const Vertex& axis1, const Vertex& axis2,
                                        bool fullCircle) {
  const bool hollow = !inner1.empty();
  const int n = outer1.size(); // vertices per ring

  if (int(outer2.size()) != n || (hollow && (int(inner1.size()) != n || int(inner2.size()) != n)))
    throw std::runtime_error("EllipToConeHelpers: the rings of the cone " + solidName + " differ in size");

  // rings in this order: outer at the start, outer at the end, inner at the start, inner at the end
  std::vector<Vertex> vertices(outer1);
  vertices.insert(vertices.end(), outer2.begin(), outer2.end());
  if (hollow) {
    vertices.insert(vertices.end(), inner1.begin(), inner1.end());
    vertices.insert(vertices.end(), inner2.begin(), inner2.end());
  } else {
    vertices.push_back(axis1);
    vertices.push_back(axis2);
  }
  const int o1 = 0, o2 = n, i1 = 2 * n, i2 = 3 * n; // first vertex of each ring
  const int c1 = 2 * n, c2 = 2 * n + 1;             // centres of the end faces (solid cone)

  dd4hep::TessellatedSolid solid(solidName, vertices);

  const int nSegments = fullCircle ? n : n - 1;
  for (int i = 0; i < nSegments; ++i) {
    const int next = (i + 1) % n;
    solid.addFacet(o1 + i, o1 + next, o2 + next); // outer side
    solid.addFacet(o1 + i, o2 + next, o2 + i);
    if (hollow) {
      solid.addFacet(i1 + i, i2 + next, i1 + next); // inner side
      solid.addFacet(i1 + i, i2 + i, i2 + next);
      solid.addFacet(o2 + i, o2 + next, i2 + next); // end face at the end
      solid.addFacet(o2 + i, i2 + next, i2 + i);
      solid.addFacet(o1 + i, i1 + next, o1 + next); // end face at the start
      solid.addFacet(o1 + i, i1 + i, i1 + next);
    } else {
      solid.addFacet(c1, o1 + next, o1 + i); // end face at the start
      solid.addFacet(c2, o2 + i, o2 + next); // end face at the end
    }
  }

  if (!fullCircle) { // cut faces at phi1 (first generator) and phi2 (last generator)
    for (int k : {0, n - 1}) {
      const int c = hollow ? i2 + k : c2; // end of the cut at the end of the cone, towards the axis
      const int d = hollow ? i1 + k : c1; // end of the cut at the start of the cone, towards the axis
      if (k == 0) {
        solid.addFacet(o1 + k, o2 + k, c);
        solid.addFacet(o1 + k, c, d);
      } else { // the final phi boundary has the opposite outward orientation
        solid.addFacet(o1 + k, c, o2 + k);
        solid.addFacet(o1 + k, d, c);
      }
    }
  }

  solid->CloseShape(true, true, false);
  return solid;
}

} // namespace ECH

#endif // DDDETECTORS_ELLIPTOCONEHELPERS_H
