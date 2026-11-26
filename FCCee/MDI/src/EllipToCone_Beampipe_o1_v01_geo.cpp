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
// Beampipe driver for elliptical cones, following k4geo_Beampipe_o1_v01: the same envelope, section loop, nocore
// switch, crossing types (ODH), transformations and placements. Only the section parameters (semi-axes a, b instead of
// radii) and the solids differ: the cones are tessellated solids (see DDDetectors/EllipToConeHelpers.h).
// The section type is a crossing type of ODH with the suffix "Ell" (e.g. "CenterEll", "PunchedCenterEll"), or the legacy
// "GeneralTraps" (on the z-axis only).
//
// Hierarchy: as in the cylinder driver (the tube of beam material is the mother, the wall its daughter), except where the
// cylinder driver punches holes out of the wall with a SubtractionSolid (PunchedCenter, PunchedUpstream, PunchedDnstream,
// UpDnstream): there the tube is a solid elliptical cone of the wall material and the beam material is its daughter
// (the holes), so no boolean subtraction is needed. With nocore only the wall is placed, as in the cylinder driver, which
// needs the boolean wall again for these types.
// Not supported: UpstreamTrapezoid.

#include "DDDetectors/EllipToConeHelpers.h"

#include "DD4hep/DD4hepUnits.h"
#include "DD4hep/DetFactoryHelper.h"
#include "DD4hep/DetType.h"
#include "DD4hep/Printout.h"

#include "DDRec/DetectorData.h"
#include "DDRec/Surface.h"

#include "XML/Utilities.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

using dd4hep::Material;
using dd4hep::Position;
using dd4hep::RotateY;
using dd4hep::RotationY;
using dd4hep::Solid;
using dd4hep::SubtractionSolid;
using dd4hep::Transform3D;
using dd4hep::UnionSolid;
using dd4hep::Volume;

namespace units = dd4hep;
using dd4hep::rec::SurfaceType;
using dd4hep::rec::Vector3D;
using dd4hep::rec::VolCone;
using dd4hep::rec::VolCylinder;

/// helper class for a simple cylinder surface parallel to z with a given length - used as IP layer
class SimpleCylinderImpl : public dd4hep::rec::VolCylinderImpl {
  double _half_length;

public:
  /// standard c'tor with all necessary arguments - origin is (0,0,0) if not given.
  SimpleCylinderImpl(dd4hep::Volume vol, SurfaceType type, double thickness_inner, double thickness_outer,
                     Vector3D origin)
      : dd4hep::rec::VolCylinderImpl(vol, type, thickness_inner, thickness_outer, origin), _half_length(0) {}
  void setHalfLength(double half_length) { _half_length = half_length; }
  void setID(dd4hep::FieldID id) { _id = id; }
  // overwrite to include points inside the inner radius of the barrel
  bool insideBounds(const Vector3D& point, double epsilon) const {
    return (std::abs(point.rho() - origin().rho()) < epsilon && std::abs(point.z()) < _half_length);
  }

  virtual std::vector<std::pair<Vector3D, Vector3D>> getLines(unsigned nMax = 100) {

    std::vector<std::pair<Vector3D, Vector3D>> lines;

    lines.reserve(nMax);

    Vector3D zv(0., 0., _half_length);
    double r = _o.rho();

    unsigned n = nMax / 4;
    double dPhi = 2. * ROOT::Math::Pi() / double(n);

    for (unsigned i = 0; i < n; ++i) {

      Vector3D rv0(r * sin(i * dPhi), r * cos(i * dPhi), 0.);
      Vector3D rv1(r * sin((i + 1) * dPhi), r * cos((i + 1) * dPhi), 0.);

      Vector3D pl0 = zv + rv0;
      Vector3D pl1 = zv + rv1;
      Vector3D pl2 = -zv + rv1;
      Vector3D pl3 = -zv + rv0;

      lines.push_back(std::make_pair(pl0, pl1));
      lines.push_back(std::make_pair(pl1, pl2));
      lines.push_back(std::make_pair(pl2, pl3));
      lines.push_back(std::make_pair(pl3, pl0));
    }
    return lines;
  }
};

class SimpleCylinder : public dd4hep::rec::VolSurface {
public:
  SimpleCylinder(dd4hep::Volume vol, dd4hep::rec::SurfaceType type, double thickness_inner, double thickness_outer,
                 Vector3D origin)
      : dd4hep::rec::VolSurface(new SimpleCylinderImpl(vol, type, thickness_inner, thickness_outer, origin)) {}
  SimpleCylinderImpl* operator->() { return static_cast<SimpleCylinderImpl*>(_surf); }
};

namespace {
/// semi-axes (a along x, b along y) of an elliptical cone at its start (1) and its end (2)
struct Cone {
  double a1, b1, a2, b2;
};

/// a plane in the frame of the volume: a point on it and a normal
struct Plane {
  Position point, normal;
};

/// the plane z = z0
Plane flatPlane(double z0) { return Plane{Position(0, 0, z0), Position(0, 0, 1)}; }

/// the plane of the face of a cutter (a tube whose axis is the z-axis of the transformation C), at z = localZ of the cutter
Plane cutterFace(const Transform3D& C, double localZ) {
  using ROOT::Math::XYZPoint;
  const XYZPoint p = C(XYZPoint(0, 0, localZ));
  const XYZPoint q0 = C(XYZPoint(0, 0, 0)), q1 = C(XYZPoint(0, 0, 1));
  return Plane{Position(p.x(), p.y(), p.z()), Position(q1.x() - q0.x(), q1.y() - q0.y(), q1.z() - q0.z())};
}
} // namespace

static dd4hep::Ref_t create_element(dd4hep::Detector& description, xml_h element, dd4hep::SensitiveDetector /*sens*/) {

  printout(dd4hep::DEBUG, "EllipToCone_Beampipe", "Creating Beampipe");

  // Access to the XML File
  xml_det_t xmlBeampipe = element;
  const std::string name = xmlBeampipe.nameStr();
  bool nocore = xmlBeampipe.nocore(false);

  dd4hep::DetElement tube(name, xmlBeampipe.id());

  // --- create an envelope volume and position it into the world ---------------------

  Volume envelope = dd4hep::xml::createPlacedEnvelope(description, element, tube);

  dd4hep::xml::setDetectorTypeFlag(element, tube);

  if (description.buildType() == dd4hep::BUILD_ENVELOPE)
    return tube;

  //-----------------------------------------------------------------------------------

  dd4hep::rec::ConicalSupportData* beampipeData = new dd4hep::rec::ConicalSupportData;

  // DD4hep/TGeo seems to need rad (as opposed to the manual)
  const double phi1 = 0;
  const double phi2 = 360.0 * units::degree;
  const bool fullCircle = ECH::isFullCircle(phi1, phi2);

  // Parameters we have to know about
  dd4hep::xml::Component xmlParameter = xmlBeampipe.child(_Unicode(parameter));
  const double crossingAngle = xmlParameter.attr<double>(_Unicode(crossingangle)) * 0.5; //  only half the angle

  double min_radius = 1.e99;

  for (xml_coll_t c(xmlBeampipe, Unicode("section")); c; ++c) {

    xml_comp_t xmlSection(c);

    ODH::ECrossType crossType;
    ECH::EShapeType shapeType = ECH::getShapeType(xmlSection.attr<std::string>(_Unicode(type)), crossType);
    const double zStart = xmlSection.attr<double>(_Unicode(start));
    const double zEnd = xmlSection.attr<double>(_Unicode(end));
    // semi-axes along x (a) and y (b) of the inner and outer ellipses at the start (1) and the end (2)
    const double aInnerStart = xmlSection.attr<double>(_Unicode(aMin1));
    const double bInnerStart = xmlSection.attr<double>(_Unicode(bMin1));
    const double aInnerEnd = xmlSection.attr<double>(_Unicode(aMin2));
    const double bInnerEnd = xmlSection.attr<double>(_Unicode(bMin2));
    const double aOuterStart = xmlSection.attr<double>(_Unicode(aMax1));
    const double bOuterStart = xmlSection.attr<double>(_Unicode(bMax1));
    const double aOuterEnd = xmlSection.attr<double>(_Unicode(aMax2));
    const double bOuterEnd = xmlSection.attr<double>(_Unicode(bMax2));
    const int nSect = xmlSection.attr<int>(_Unicode(nSect)); // number of sectors (traps) or of polygon edges (tess)
    Material sectionMat = description.material(xmlSection.materialStr());
    const std::string volName = "tube_" + xmlSection.nameStr();

    // the DDRec surfaces below are circular: they take the semi-axes a along x as their radii
    const double rInnerStart = aInnerStart;
    const double rInnerEnd = aInnerEnd;
    const double rOuterStart = aOuterStart;
    const double thickness = rOuterStart - rInnerStart;

    std::stringstream pipeInfo;
    pipeInfo << std::setw(8) << zStart / units::mm << std::setw(8) << zEnd / units::mm << std::setw(8)
             << aInnerStart / units::mm << std::setw(8) << bInnerStart / units::mm << std::setw(8)
             << aInnerEnd / units::mm << std::setw(8) << bInnerEnd / units::mm << std::setw(8)
             << aOuterStart / units::mm << std::setw(8) << bOuterStart / units::mm << std::setw(8)
             << aOuterEnd / units::mm << std::setw(8) << bOuterEnd / units::mm << std::setw(8) << nSect
             << std::setw(8) << crossType << std::setw(35) << volName << std::setw(15) << sectionMat.name();

    printout(dd4hep::INFO, "EllipToCone_Beampipe", pipeInfo.str());

    if (crossType == ODH::kCenter && shapeType == ECH::kEll) { // store only the central sections !
      dd4hep::rec::ConicalSupportData::Section section;
      section.rInner = rInnerStart;
      section.rOuter = rOuterStart;
      section.zPos = zStart;
      beampipeData->sections.push_back(section);
    }

    // things which can be calculated immediately
    const double zHalf = fabs(zEnd - zStart) * 0.5;       // half z length of the cone
    const double zPosition = fabs(zEnd + zStart) * 0.5;   // middle z position
    Material coreMaterial = description.material("beam"); // always the same
    Material wallMaterial = sectionMat;

    // this could mess up your geometry, so better check it
    if (not ODH::checkForSensibleGeometry(crossingAngle, crossType)) {

      throw std::runtime_error(" EllipToCone_Beampipe_o1_v01_geo.cpp : checkForSensibleGeometry() failed ");
      //      return false;
    }
    const double rotateAngle =
        ODH::getCurrentAngle(crossingAngle, crossType); // for the placement at +z (better make it const now)
    const double mirrorAngle = M_PI - rotateAngle;      // for the "mirrored" placement at -z
    // the "mirroring" in fact is done by a rotation of (almost) 180 degrees around the y-axis

    // if inner and outer semi-axes are equal, then omit the tube wall
    const bool hasWall = (aInnerStart != aOuterStart || bInnerStart != bOuterStart || aInnerEnd != aOuterEnd ||
                          bInnerEnd != bOuterEnd);

    const Cone outerCone{aOuterStart, bOuterStart, aOuterEnd, bOuterEnd};
    const Cone innerCone{aInnerStart, bInnerStart, aInnerEnd, bInnerEnd};

    // tessellated elliptical cone: outer (and, if given, inner) semi-axes between the two end planes, with the
    // transformation T from the frame of the cone to the frame of the volume; L is the half length of the cone
    auto ellCone = [&](const std::string& solidName, const Cone& outer, const Cone* inner, double L,
                       const Transform3D& T, const Plane& planeStart, const Plane& planeEnd) -> Solid {
      auto ring = [&](const Cone& cone, const Plane& plane) {
        return ECH::generatorRing(cone.a1, cone.b1, cone.a2, cone.b2, L, nSect, phi1, phi2, T, plane.point,
                                  plane.normal);
      };
      std::vector<ECH::Vertex> inner1, inner2;
      ECH::Vertex axis1(0, 0, 0), axis2(0, 0, 0);
      // A zero bore is a solid cone, without a collapsed inner surface on the axis.
      if (inner && (inner->a1 != 0 || inner->b1 != 0 || inner->a2 != 0 || inner->b2 != 0)) {
        inner1 = ring(*inner, planeStart);
        inner2 = ring(*inner, planeEnd);
      } else {
        axis1 = ECH::axisPoint(L, T, planeStart.point, planeStart.normal);
        axis2 = ECH::axisPoint(L, T, planeEnd.point, planeEnd.normal);
      }
      return ECH::constructTessSolid(solidName, ring(outer, planeStart), ring(outer, planeEnd), inner1, inner2, axis1,
                                     axis2, fullCircle);
    };
    // the same with flat end faces z = -zFace and z = +zFace
    auto flatCone = [&](const std::string& solidName, const Cone& outer, const Cone* inner, double L,
                        const Transform3D& T, double zFace) -> Solid {
      return ellCone(solidName, outer, inner, L, T, flatPlane(-zFace), flatPlane(+zFace));
    };

    switch (crossType) {
    case ODH::kCenter:
    case ODH::kUpstream:
    case ODH::kDnstream: {
      // a volume on the z-axis, on the upstream branch, or on the downstream branch

      // absolute transformations for the placement in the world
      Transform3D transformer(RotationY(rotateAngle), RotateY(Position(0, 0, zPosition), rotateAngle));
      Transform3D transmirror(RotationY(mirrorAngle), RotateY(Position(0, 0, zPosition), mirrorAngle));

      if (shapeType == ECH::kGeneralTraps) {
        // an elliptical cone on the z-axis made of nSect general trapezoids

        // solids for the tube (including vacuum and wall): solid sectors of the outer cone
        std::vector<Solid> tubeSolid = ECH::constructGeneralTrapsTube(volName + "_solid", zHalf, nSect, aOuterStart,
                                                                      bOuterStart, aOuterEnd, bOuterEnd);

        if (hasWall) {

          // the wall solids: hollow sectors, each one inside the tube sector of the same index
          std::vector<Solid> wallSolid =
              ECH::constructGeneralTrapsWall(volName + "_wall_solid", zHalf, nSect, aInnerStart, bInnerStart,
                                             aOuterStart, bOuterStart, aInnerEnd, bInnerEnd, aOuterEnd, bOuterEnd);

          for (int i = 0; i < nSect; ++i) {
            const std::string sector = "_" + std::to_string(i);

            // tube consists of vacuum
            // place tube twice explicitely, as in k4geo_Beampipe_o1_v01
            Volume tubeLog(volName + "_0" + sector, tubeSolid[i], coreMaterial);
            Volume tubeLog2(volName + "_1" + sector, tubeSolid[i], coreMaterial);

            // the wall consists of the material given in the XML
            Volume wallLog(volName + "_wall_0" + sector, wallSolid[i], wallMaterial);
            Volume wallLog2(volName + "_wall_1" + sector, wallSolid[i], wallMaterial);

            wallLog.setVisAttributes(description, "TubeVis");
            wallLog2.setVisAttributes(description, "TubeVis");
            tubeLog.setVisAttributes(description, "VacVis");
            tubeLog2.setVisAttributes(description, "VacVis");

            if (nocore) {

              // placement of the wall only
              envelope.placeVolume(wallLog, transformer);
              envelope.placeVolume(wallLog2, transmirror);

            } else {

              // placement of the tube in the world, both at +z and -z
              envelope.placeVolume(tubeLog, transformer);
              envelope.placeVolume(tubeLog2, transmirror);

              // placement as a daughter volume of the tube, will appear in both placements of the tube
              tubeLog.placeVolume(wallLog, Transform3D());
              tubeLog2.placeVolume(wallLog2, Transform3D());
            }
          }
        }

      } else {
        // an elliptical cone made of one tessellated solid

        // solid for the tube (including vacuum and wall): a solid cone
        Solid tubeSolid = flatCone(volName + "_solid", outerCone, nullptr, zHalf, Transform3D(), zHalf);

        // tube consists of vacuum
        // place tube twice explicitely so we can attach surfaces to each one
        Volume tubeLog(volName + "_0", tubeSolid, coreMaterial);
        Volume tubeLog2(volName + "_1", tubeSolid, coreMaterial);

        if (hasWall) {

          // the wall solid: a hollow cone
          Solid wallSolid = flatCone(volName + "_wall_solid", outerCone, &innerCone, zHalf, Transform3D(), zHalf);

          // the wall consists of the material given in the XML
          Volume wallLog(volName + "_wall_0", wallSolid, wallMaterial);
          Volume wallLog2(volName + "_wall_1", wallSolid, wallMaterial);

          if (crossType == ODH::kCenter) {

            // add surface for tracking ....
            const bool isCylinder = (rInnerStart == rInnerEnd);

            if (isCylinder) { // cylinder

              Vector3D ocyl(rInnerStart + thickness / 2., 0., 0.);

              VolCylinder cylSurf1(wallLog, SurfaceType(SurfaceType::Helper), 0.5 * thickness, 0.5 * thickness, ocyl);
              VolCylinder cylSurf2(wallLog2, SurfaceType(SurfaceType::Helper), 0.5 * thickness, 0.5 * thickness, ocyl);

              dd4hep::rec::volSurfaceList(tube)->push_back(cylSurf1);
              dd4hep::rec::volSurfaceList(tube)->push_back(cylSurf2);

            } else { // cone

              const double dr = rInnerEnd - rInnerStart;
              const double theta = atan2(dr, 2. * zHalf);

              Vector3D ocon(rInnerStart + 0.5 * (dr + thickness), 0., 0.);

              Vector3D v(1., 0., theta, Vector3D::spherical);

              VolCone conSurf1(wallLog, SurfaceType(SurfaceType::Helper), 0.5 * thickness, 0.5 * thickness, v, ocon);
              VolCone conSurf2(wallLog2, SurfaceType(SurfaceType::Helper), 0.5 * thickness, 0.5 * thickness, v, ocon);

              dd4hep::rec::volSurfaceList(tube)->push_back(conSurf1);
              dd4hep::rec::volSurfaceList(tube)->push_back(conSurf2);
            }

            if (rInnerStart < min_radius)
              min_radius = rInnerStart;
            if (rOuterStart < min_radius)
              min_radius = rOuterStart;
          }

          wallLog.setVisAttributes(description, "TubeVis");
          wallLog2.setVisAttributes(description, "TubeVis");
          tubeLog.setVisAttributes(description, "VacVis");
          tubeLog2.setVisAttributes(description, "VacVis");

          if (nocore) {

            // placement of the wall only
            envelope.placeVolume(wallLog, transformer);
            envelope.placeVolume(wallLog2, transmirror);

          } else {

            // placement of the tube in the world, both at +z and -z
            envelope.placeVolume(tubeLog, transformer);
            envelope.placeVolume(tubeLog2, transmirror);

            // placement as a daughter volume of the tube, will appear in both placements of the tube
            tubeLog.placeVolume(wallLog, Transform3D());
            tubeLog2.placeVolume(wallLog2, Transform3D());
          }
        }
      }
    } break;

    case ODH::kPunchedCenter: {
      // a volume on the z-axis with two mandatory inner holes
      // (the tube is a solid elliptical cone of the wall material, the holes are its daughters of beam material)

      // just alias names denoting what is meant here (the database entries are "abused" in this case)
      const Cone upstreamPunch{aInnerStart, bInnerStart, aInnerStart, bInnerStart};
      const Cone dnstreamPunch{aInnerEnd, bInnerEnd, aInnerEnd, bInnerEnd};
      // Keep the existing minimum size, but reject a missing/degenerate hole instead of silently omitting it.
      if (!(std::isfinite(aInnerStart) && std::isfinite(bInnerStart) && std::isfinite(aInnerEnd) &&
            std::isfinite(bInnerEnd) && aInnerStart > 1e-6 && bInnerStart > 1e-6 && aInnerEnd > 1e-6 &&
            bInnerEnd > 1e-6)) {
        throw std::runtime_error("EllipToCone_Beampipe: PunchedCenterEll section '" + xmlSection.nameStr() +
                                 "' requires both upstream and downstream holes: aMin1, bMin1, aMin2 and bMin2 "
                                 "must be finite and greater than 1e-6 in internal length units");
      }

      // relative transformations of the holes in the tube
      Transform3D upstreamTransformer(RotationY(-crossingAngle), Position(zPosition * tan(-crossingAngle), 0, 0));
      Transform3D dnstreamTransformer(RotationY(+crossingAngle), Position(zPosition * tan(+crossingAngle), 0, 0));

      // absolute transformations for the final placement in the world (angles always equal zero and 180 deg)
      Transform3D placementTransformer(RotationY(rotateAngle), RotateY(Position(0, 0, zPosition), rotateAngle));
      Transform3D placementTransmirror(RotationY(mirrorAngle), RotateY(Position(0, 0, zPosition), mirrorAngle));

      // solid for the tube (including vacuum and wall): a solid cone
      Solid tubeSolid = flatCone(volName + "_solid", outerCone, nullptr, zHalf, Transform3D(), zHalf);

      // the holes can be asymmetric and therefore have to be created twice:
      // one time in the "right" way, another time in the "reverse" way, because the "mirroring"
      // rotation around the y-axis will not only exchange +z and -z, but also +x and -x

      if (nocore) {
        // placement of the wall only: the cone from which the holes are punched out, as in the cylinder driver
        // (the holes are longer than the cone, since a boolean solid needs cutters that protrude)
        Solid upstreamHole0 =
            flatCone(volName + "_upstream_hole_0", upstreamPunch, nullptr, zHalf, upstreamTransformer, 5 * zHalf);
        Solid upstreamHole1 =
            flatCone(volName + "_upstream_hole_1", upstreamPunch, nullptr, zHalf, dnstreamTransformer, 5 * zHalf); // [sic]
        SubtractionSolid tmpSolid0(tubeSolid, upstreamHole0);
        SubtractionSolid tmpSolid1(tubeSolid, upstreamHole1);
        Solid dnstreamHole0 =
            flatCone(volName + "_dnstream_hole_0", dnstreamPunch, nullptr, zHalf, dnstreamTransformer, 5 * zHalf);
        Solid dnstreamHole1 =
            flatCone(volName + "_dnstream_hole_1", dnstreamPunch, nullptr, zHalf, upstreamTransformer, 5 * zHalf); // [sic]
        SubtractionSolid wallSolid0(tmpSolid0, dnstreamHole0);
        SubtractionSolid wallSolid1(tmpSolid1, dnstreamHole1);

        Volume wallLog0(volName + "_wall_0", wallSolid0, wallMaterial);
        Volume wallLog1(volName + "_wall_1", wallSolid1, wallMaterial);
        wallLog0.setVisAttributes(description, "TubeVis");
        wallLog1.setVisAttributes(description, "TubeVis");

        envelope.placeVolume(wallLog0, placementTransformer);
        envelope.placeVolume(wallLog1, placementTransmirror);

      } else {

        // the tube consists of the material given in the XML, with two daughters of vacuum
        Volume tubeLog0(volName + "_0", tubeSolid, wallMaterial);
        Volume tubeLog1(volName + "_1", tubeSolid, wallMaterial);
        tubeLog0.setVisAttributes(description, "TubeVis");
        tubeLog1.setVisAttributes(description, "TubeVis");

        // the holes end exactly in the end faces of the tube
        Volume upstreamVacLog0(
            volName + "_vac_0_upstream",
            flatCone(volName + "_upstream_hole_0", upstreamPunch, nullptr, zHalf, upstreamTransformer, zHalf), coreMaterial);
        Volume upstreamVacLog1(
            volName + "_vac_1_upstream",
            flatCone(volName + "_upstream_hole_1", upstreamPunch, nullptr, zHalf, dnstreamTransformer, zHalf), coreMaterial); // [sic]
        upstreamVacLog0.setVisAttributes(description, "VacVis");
        upstreamVacLog1.setVisAttributes(description, "VacVis");
        tubeLog0.placeVolume(upstreamVacLog0, Position());
        tubeLog1.placeVolume(upstreamVacLog1, Position());

        Volume dnstreamVacLog0(
            volName + "_vac_0_dnstream",
            flatCone(volName + "_dnstream_hole_0", dnstreamPunch, nullptr, zHalf, dnstreamTransformer, zHalf), coreMaterial);
        Volume dnstreamVacLog1(
            volName + "_vac_1_dnstream",
            flatCone(volName + "_dnstream_hole_1", dnstreamPunch, nullptr, zHalf, upstreamTransformer, zHalf), coreMaterial); // [sic]
        dnstreamVacLog0.setVisAttributes(description, "VacVis");
        dnstreamVacLog1.setVisAttributes(description, "VacVis");
        tubeLog0.placeVolume(dnstreamVacLog0, Position());
        tubeLog1.placeVolume(dnstreamVacLog1, Position());

        // placement of the tube in the world, both at +z and -z
        envelope.placeVolume(tubeLog0, placementTransformer);
        envelope.placeVolume(tubeLog1, placementTransmirror);
      }

      break;
    }

    case ODH::kPunchedUpstream:
    case ODH::kPunchedDnstream: {
      // a volume on the upstream or downstream branch with two inner holes: one along its own axis and one at an angle
      // (the tube is a solid elliptical cone of the wall material, the holes are its daughters of beam material)

      // just alias names denoting what is meant here (the database entries are "abused" in this case)
      const Cone centerPunch = (crossType == ODH::kPunchedUpstream)
                                   ? Cone{aInnerStart, bInnerStart, aInnerStart, bInnerStart}
                                   : Cone{aInnerEnd, bInnerEnd, aInnerEnd, bInnerEnd};
      const Cone offsetPunch = (crossType == ODH::kPunchedDnstream)
                                   ? Cone{aInnerStart, bInnerStart, aInnerStart, bInnerStart}
                                   : Cone{aInnerEnd, bInnerEnd, aInnerEnd, bInnerEnd};
      const bool hasCenterPunch = (centerPunch.a1 > 0 && centerPunch.b1 > 0);
      const bool hasOffsetPunch = (offsetPunch.a1 > 0 && offsetPunch.b1 > 0);

      // relative transformations of the offset hole in the tube
      Transform3D punchTransformer(RotationY(-2 * rotateAngle), Position(zPosition * tan(-2 * rotateAngle), 0, 0));
      Transform3D punchTransmirror(RotationY(+2 * rotateAngle), Position(zPosition * tan(+2 * rotateAngle), 0, 0));

      // absolute transformations for the final placement in the world
      Transform3D placementTransformer(RotationY(rotateAngle), RotateY(Position(0, 0, zPosition), rotateAngle));
      Transform3D placementTransmirror(RotationY(mirrorAngle), RotateY(Position(0, 0, zPosition), mirrorAngle));

      // the offset holes can be asymmetric and therefore have to be created twice:
      // one time in the "right" way, another time in the "reverse" way, because the "mirroring"
      // rotation around the y-axis will not only exchange +z and -z, but also +x and -x

      if (nocore) {
        // placement of the wall only: the cone with the hole along its axis, from which the offset hole is punched out
        // (the hole is longer than the cone, since a boolean solid needs cutters that protrude)
        Solid wholeSolid = flatCone(volName + "_whole_solid", outerCone, &centerPunch, zHalf, Transform3D(), zHalf);
        Solid wallSolid0 = wholeSolid, wallSolid1 = wholeSolid;
        if (hasOffsetPunch) {
          Solid hole0 = flatCone(volName + "_offset_hole_0", offsetPunch, nullptr, zHalf, punchTransformer, 5 * zHalf);
          Solid hole1 = flatCone(volName + "_offset_hole_1", offsetPunch, nullptr, zHalf, punchTransmirror, 5 * zHalf);
          wallSolid0 = SubtractionSolid(wholeSolid, hole0);
          wallSolid1 = SubtractionSolid(wholeSolid, hole1);
        }

        Volume wallLog0(volName + "_wall_0", wallSolid0, wallMaterial);
        Volume wallLog1(volName + "_wall_1", wallSolid1, wallMaterial);
        wallLog0.setVisAttributes(description, "TubeVis");
        wallLog1.setVisAttributes(description, "TubeVis");

        envelope.placeVolume(wallLog0, placementTransformer);
        envelope.placeVolume(wallLog1, placementTransmirror);

      } else {

        // solid for the tube (including vacuum and wall): a solid cone
        Solid tubeSolid = flatCone(volName + "_solid", outerCone, nullptr, zHalf, Transform3D(), zHalf);

        // the tube consists of the material given in the XML (will later have two daughters of vacuum)
        Volume tubeLog0(volName + "_0", tubeSolid, wallMaterial);
        Volume tubeLog1(volName + "_1", tubeSolid, wallMaterial);
        tubeLog0.setVisAttributes(description, "TubeVis");
        tubeLog1.setVisAttributes(description, "TubeVis");

        // the holes end exactly in the end faces of the tube
        if (hasCenterPunch) {
          Solid centerHole = flatCone(volName + "_center_hole", centerPunch, nullptr, zHalf, Transform3D(), zHalf);
          Volume centerLog0(volName + "_vac_0_center", centerHole, coreMaterial);
          Volume centerLog1(volName + "_vac_1_center", centerHole, coreMaterial);
          centerLog0.setVisAttributes(description, "VacVis");
          centerLog1.setVisAttributes(description, "VacVis");
          tubeLog0.placeVolume(centerLog0, Position());
          tubeLog1.placeVolume(centerLog1, Position());
        }
        if (hasOffsetPunch) {
          Volume offsetLog0(volName + "_vac_0_offset",
                            flatCone(volName + "_offset_hole_0", offsetPunch, nullptr, zHalf, punchTransformer, zHalf),
                            coreMaterial);
          Volume offsetLog1(volName + "_vac_1_offset",
                            flatCone(volName + "_offset_hole_1", offsetPunch, nullptr, zHalf, punchTransmirror, zHalf),
                            coreMaterial);
          offsetLog0.setVisAttributes(description, "VacVis");
          offsetLog1.setVisAttributes(description, "VacVis");
          tubeLog0.placeVolume(offsetLog0, Position());
          tubeLog1.placeVolume(offsetLog1, Position());
        }

        // placement of the tube in the world, both at +z and -z
        envelope.placeVolume(tubeLog0, placementTransformer);
        envelope.placeVolume(tubeLog1, placementTransmirror);
      }

      break;
    }

    case ODH::kUpstreamClippedFront:
    case ODH::kDnstreamClippedFront:
    case ODH::kUpstreamSlicedFront:
    case ODH::kDnstreamSlicedFront:
    case ODH::kUpstreamClippedRear:
    case ODH::kDnstreamClippedRear:
    case ODH::kUpstreamSlicedRear:
    case ODH::kDnstreamSlicedRear:
    case ODH::kUpstreamClippedBoth:
    case ODH::kDnstreamClippedBoth:
    case ODH::kUpstreamSlicedBoth:
    case ODH::kDnstreamSlicedBoth: {
      // a volume on the upstream or donwstream branch, but with the front, the rear, or both faces parallel to the
      // xy-plane or to a piece tilted in the other direction ("sliced" like a salami with 2 * rotateAngle)
      // (implemented as a slightly longer cone whose end(s) end on the face of the volume used for clipping in the
      // cylinder driver, so no boolean solid is needed; the three cylinder cases are one here)

      const bool clipFront = (crossType == ODH::kUpstreamClippedFront || crossType == ODH::kDnstreamClippedFront ||
                              crossType == ODH::kUpstreamSlicedFront || crossType == ODH::kDnstreamSlicedFront);
      const bool clipRear = (crossType == ODH::kUpstreamClippedRear || crossType == ODH::kDnstreamClippedRear ||
                             crossType == ODH::kUpstreamSlicedRear || crossType == ODH::kDnstreamSlicedRear);
      const bool clipBoth = (!clipFront && !clipRear);
      const bool clipped = (crossType == ODH::kUpstreamClippedFront || crossType == ODH::kDnstreamClippedFront ||
                            crossType == ODH::kUpstreamClippedRear || crossType == ODH::kDnstreamClippedRear ||
                            crossType == ODH::kUpstreamClippedBoth || crossType == ODH::kDnstreamClippedBoth);

      // the size of the volume which is used for clipping in the cylinder driver (the right order of magnitude for
      // the protruding part of the cone), here only for the length of the cone and its position
      const double clipSize = clipFront ? std::max(aOuterStart, bOuterStart) : std::max(aOuterEnd, bOuterEnd);
      const double clipAngle = clipped ? (rotateAngle) : (2 * rotateAngle);

      // half length of the (longer) cone, and the shift of its centre along z
      const double coneHalf = clipBoth ? zHalf + clipSize : zHalf + clipSize / 2;
      const double coneShift = clipFront ? -clipSize / 2 : (clipRear ? clipSize / 2 : 0.);

      // the shifts of the clipping faces relative to the centre of the cone
      const double clipShiftFrnt = (zStart - clipSize) / cos(clipAngle) - (zPosition + coneShift);
      const double clipShiftRear = (zEnd + clipSize) / cos(clipAngle) - (zPosition + coneShift);

      // absolute transformations for the final placement in the world
      Transform3D placementTransformer(RotationY(rotateAngle),
                                       RotateY(Position(0, 0, zPosition + coneShift), rotateAngle));
      Transform3D placementTransmirror(RotationY(mirrorAngle),
                                       RotateY(Position(0, 0, zPosition + coneShift), mirrorAngle));

      // the clipped solids can be asymmetric and therefore have to be created twice:
      // one time in the "right" way (0), another time in the "reverse" way (1)
      Solid tubeSolid[2], wallSolid[2];
      for (int v = 0; v < 2; ++v) {
        const double sign = (v == 0) ? -1. : +1.;
        Transform3D clipTransFrnt(RotationY(sign * clipAngle), Position(0, 0, clipShiftFrnt));
        Transform3D clipTransRear(RotationY(sign * clipAngle), Position(0, 0, clipShiftRear));

        // the face at the start / at the end of the cone: the face of the clipping volume, or the flat end face
        const Plane planeStart = (clipFront || clipBoth) ? cutterFace(clipTransFrnt, +clipSize) : flatPlane(-coneHalf);
        const Plane planeEnd = (clipRear || clipBoth) ? cutterFace(clipTransRear, -clipSize) : flatPlane(+coneHalf);

        const std::string vol = std::to_string(v);
        // solid for the tube (including vacuum and wall): a solid cone
        tubeSolid[v] = ellCone(volName + "_solid_" + vol, outerCone, nullptr, coneHalf, Transform3D(), planeStart, planeEnd);
        // the wall solid: a hollow cone
        if (hasWall)
          wallSolid[v] = ellCone(volName + "_wall_solid_" + vol, outerCone, &innerCone, coneHalf, Transform3D(),
                                 planeStart, planeEnd);
      }

      // tube consists of vacuum (will later have a daughter)
      Volume tubeLog0(volName + "_0", tubeSolid[0], coreMaterial);
      Volume tubeLog1(volName + "_1", tubeSolid[1], coreMaterial);

      if (nocore == false) {
        // placement of the tube in the world, both at +z and -z
        envelope.placeVolume(tubeLog0, placementTransformer);
        envelope.placeVolume(tubeLog1, placementTransmirror);
      }

      if (hasWall) {
        // the wall consists of the material given in the database
        Volume wallLog0(volName + "_wall_0", wallSolid[0], wallMaterial);
        Volume wallLog1(volName + "_wall_1", wallSolid[1], wallMaterial);

        wallLog0.setVisAttributes(description, "TubeVis");
        wallLog1.setVisAttributes(description, "TubeVis");

        tubeLog0.setVisAttributes(description, "VacVis");
        tubeLog1.setVisAttributes(description, "VacVis");
        if (nocore == false) {
          // placement as a daughter volumes of the tube
          tubeLog0.placeVolume(wallLog0, Position());
          tubeLog1.placeVolume(wallLog1, Position());
        } else { // placement of the wall only
          envelope.placeVolume(wallLog0, placementTransformer);
          envelope.placeVolume(wallLog1, placementTransmirror);
        }
      }
    } break;

    case ODH::kUpDnstream: {
      // the upstream AND the downstream branch built together as one solid, so that the two walls
      // are merged where they intersect near the crossing (instead of two overlapping cones):
      //   U(r) = union of the upstream and the downstream solid cones of semi-axes r
      // The tube is U(outer) of the wall material and the beam material U(inner) is its daughter (the two bores), so no
      // subtraction is needed. With nocore the wall U(outer) - U(inner) is placed alone, as in the cylinder driver.
      // far from the crossing this is just the classic Upstream + Dnstream pair

      // the angles of the two branches, exactly as for kUpstream and kDnstream
      const double upstreamAngle = ODH::getCurrentAngle(crossingAngle, ODH::kUpstream);
      const double dnstreamAngle = ODH::getCurrentAngle(crossingAngle, ODH::kDnstream);

      // absolute transformations of the two branches at +z (same as for kUpstream and kDnstream)
      Transform3D upstreamTransformer(RotationY(upstreamAngle), RotateY(Position(0, 0, zPosition), upstreamAngle));
      Transform3D dnstreamTransformer(RotationY(dnstreamAngle), RotateY(Position(0, 0, zPosition), dnstreamAngle));

      // the solid is built in the frame of the upstream branch: position of the downstream cone in that frame
      Transform3D dnInUpFrame = upstreamTransformer.Inverse() * dnstreamTransformer;

      // absolute transformations for the final placement in the world: at +z the frame of the upstream branch;
      // at -z the "mirrored" downstream transformation, i.e. the +z pair rotated by 180 deg around the y-axis,
      // which puts the upstream and downstream branches exactly where kUpstream and kDnstream put them at -z
      const double pairMirrorAngle = M_PI - dnstreamAngle;
      Transform3D placementTransformer = upstreamTransformer;
      Transform3D placementTransmirror(RotationY(pairMirrorAngle), RotateY(Position(0, 0, zPosition), pairMirrorAngle));

      // if inner and outer semi-axes are equal, then omit the tube wall
      if (hasWall) {

        // solid for the tube (including vacuum and wall): boolean union of the two solid cones
        Solid outerSolid = flatCone(volName + "_solid", outerCone, nullptr, zHalf, Transform3D(), zHalf);
        UnionSolid tubeSolid(outerSolid, outerSolid, dnInUpFrame);

        // the two bores: the two solid inner cones
        const bool hasBore = (aInnerStart > 0 || bInnerStart > 0 || aInnerEnd > 0 || bInnerEnd > 0);
        Solid boreSolid;
        if (hasBore) {
          Solid innerSolid = flatCone(volName + "_bore_solid", innerCone, nullptr, zHalf, Transform3D(), zHalf);
          boreSolid = UnionSolid(innerSolid, innerSolid, dnInUpFrame);
        }

        if (nocore) { // For layers stacked on top of each other, to avoid placing vacuum core more than once

          // the wall: the two solid outer cones minus the two bores
          Solid wallSolid = tubeSolid;
          if (hasBore)
            wallSolid = SubtractionSolid(tubeSolid, boreSolid);

          Volume wallLog0(volName + "_wall_0", wallSolid, wallMaterial);
          Volume wallLog1(volName + "_wall_1", wallSolid, wallMaterial);
          wallLog0.setVisAttributes(description, "TubeVis");
          wallLog1.setVisAttributes(description, "TubeVis");

          // placement of the wall only
          envelope.placeVolume(wallLog0, placementTransformer);
          envelope.placeVolume(wallLog1, placementTransmirror);

        } else {

          // the tube consists of the material given in the XML
          Volume tubeLog0(volName + "_0", tubeSolid, wallMaterial);
          Volume tubeLog1(volName + "_1", tubeSolid, wallMaterial);
          tubeLog0.setVisAttributes(description, "TubeVis");
          tubeLog1.setVisAttributes(description, "TubeVis");

          // the bores consist of vacuum, as daughters of the tube
          if (hasBore) {
            Volume vacLog0(volName + "_vac_0", boreSolid, coreMaterial);
            Volume vacLog1(volName + "_vac_1", boreSolid, coreMaterial);
            vacLog0.setVisAttributes(description, "VacVis");
            vacLog1.setVisAttributes(description, "VacVis");
            tubeLog0.placeVolume(vacLog0, Transform3D());
            tubeLog1.placeVolume(vacLog1, Transform3D());
          }

          // placement of the tube in the world, both at +z and -z
          envelope.placeVolume(tubeLog0, placementTransformer);
          envelope.placeVolume(tubeLog1, placementTransmirror);
        }
      }
      break;
    }

    default: {
      throw std::runtime_error(" EllipToCone_Beampipe_o1_v01_geo.cpp : crossing type not supported (fatal failure) !! ??  ");
    }
    } // end switch
  } // for all xmlSections

  // ######################################################################################################################################################################

  // add a surface just inside the beampipe for tracking:
  if (nocore == false && min_radius < 1.e98) { // (only if there is a circular section with a surface)
    Vector3D oIPCyl((min_radius - 1.e-3), 0., 0.);
    SimpleCylinder ipCylSurf(envelope, SurfaceType(SurfaceType::Helper), 1.e-5, 1e-5, oIPCyl);
    // the length does not really matter here as long as it is long enough for all tracks ...
    ipCylSurf->setHalfLength(100 * units::cm);
    dd4hep::rec::volSurfaceList(tube)->push_back(ipCylSurf);
  }

  tube.addExtension<dd4hep::rec::ConicalSupportData>(beampipeData);

  //--------------------------------------

  tube.setVisAttributes(description, xmlBeampipe.visStr(), envelope);

  return tube;
}
DECLARE_DETELEMENT(EllipToCone_Beampipe_o1_v01, create_element)
