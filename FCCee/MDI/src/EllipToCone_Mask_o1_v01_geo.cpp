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
// Mask driver for elliptical cones, following k4geo_Mask_o1_v01: the same detector, section loop, crossing types (ODH),
// transformations and placements at +z and -z. Only the section parameters (semi-axes a, b instead of radii) and the
// solids differ: the cones are tessellated solids (see DDDetectors/EllipToConeHelpers.h).
// The section type is a crossing type of ODH with the suffix "Ell" (e.g. "CenterEll", "PunchedCenterEll"), or the legacy
// "GeneralTraps" (on the z-axis only).
//
// Where the cylinder driver punches holes out of the mask with a SubtractionSolid (PunchedCenter, PunchedUpstream,
// PunchedDnstream, UpDnstream), the volume is a solid elliptical cone of the mask material and the holes are its
// daughters of beam material, so no boolean subtraction is needed.
// Not supported: UpstreamTrapezoid.
#include "DDDetectors/EllipToConeHelpers.h"

#include "DD4hep/DD4hepUnits.h"
#include "DD4hep/DetFactoryHelper.h"
#include "DD4hep/DetType.h"
#include "DD4hep/Printout.h"
#include "DDRec/DetectorData.h"
#include "XML/Utilities.h"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

using dd4hep::Assembly;
using dd4hep::Detector;
using dd4hep::Material;
using dd4hep::PlacedVolume;
using dd4hep::Position;
using dd4hep::Ref_t;
using dd4hep::RotateX;
using dd4hep::RotateY;
using dd4hep::RotationX;
using dd4hep::RotationY;
using dd4hep::SensitiveDetector;
using dd4hep::Solid;
using dd4hep::Transform3D;
using dd4hep::UnionSolid;
using dd4hep::Volume;

namespace units = dd4hep;

namespace {
/// semi-axes (a along x, b along y) of an elliptical cone at its start (1) and its end (2)
struct Cone {
  double a1, b1, a2, b2;
};
} // namespace

static Ref_t create_detector(Detector& description, xml_h xmlHandle, SensitiveDetector sens) {

  printout(dd4hep::DEBUG, "EllipToCone_Mask", "Creating Mask");

  // Access to the XML File
  xml_det_t xmlMask = xmlHandle;
  const std::string name = xmlMask.nameStr();

  //--------------------------------
  Assembly envelope(name + "_assembly");
  //--------------------------------

  dd4hep::DetElement tube(name, xmlMask.id());

  bool rotationX = false;

  // Parameters we have to know about
  dd4hep::xml::Component xmlParameter = xmlMask.child(_Unicode(parameter));
  const double crossingAngle = xmlParameter.attr<double>(_Unicode(crossingangle)) * 0.5; //  only half the angle

  if (xmlParameter.hasAttr(_Unicode(rotationX)))
    rotationX = xmlParameter.attr<bool>(_Unicode(rotationX));

  int counter = 0;
  for (xml_coll_t c(xmlMask, Unicode("section")); c; ++c, counter++) {

    xml_comp_t xmlSection(c);
    bool isSensitive = false;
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

    double phi1 = 0;
    double phi2 = 360.0 * units::degree;
    if (xmlSection.hasAttr(_U(phi1)))
      phi1 = xmlSection.attr<double>(_U(phi1));
    if (xmlSection.hasAttr(_U(phi2)))
      phi2 = xmlSection.attr<double>(_U(phi2));
    const bool fullCircle = ECH::isFullCircle(phi1, phi2);

    std::string ssensitive = "none";
    if (xmlSection.hasAttr(_U(sensitive))) {
      isSensitive = true;
      ssensitive = xmlSection.attr<std::string>(_U(sensitive));
      sens.setType(
          xmlSection.attr<std::string>(_U(sensitive))); // decide the type of SD (tracker / calorimeter) check for k4run
      printout(dd4hep::DEBUG, "sensitive in sens ", ssensitive);
    }

    std::stringstream pipeInfo;
    pipeInfo << std::setw(8) << zStart / units::mm << std::setw(8) << zEnd / units::mm << std::setw(8)
             << aInnerStart / units::mm << std::setw(8) << bInnerStart / units::mm << std::setw(8)
             << aInnerEnd / units::mm << std::setw(8) << bInnerEnd / units::mm << std::setw(8)
             << aOuterStart / units::mm << std::setw(8) << bOuterStart / units::mm << std::setw(8)
             << aOuterEnd / units::mm << std::setw(8) << bOuterEnd / units::mm << std::setw(8) << nSect
             << std::setw(8) << crossType << std::setw(35) << volName << std::setw(15) << sectionMat.name()
             << std::setw(8) << phi1 << std::setw(8) << phi2 << std::setw(8) << ssensitive;

    printout(dd4hep::INFO, "EllipToCone_Mask", pipeInfo.str());

    // things which can be calculated immediately
    const double zHalf = fabs(zEnd - zStart) * 0.5;     // half z length of the cone
    const double zPosition = fabs(zEnd + zStart) * 0.5; // middle z position
    Material material = sectionMat;
    Material coreMaterial = description.material("beam"); // the material of the holes

    // this could mess up your geometry, so better check it
    if (not ODH::checkForSensibleGeometry(crossingAngle, crossType)) {
      throw std::runtime_error(" EllipToCone_Mask_o1_v01_geo.cpp : checkForSensibleGeometry() failed ");
    }

    const double rotateAngle =
        ODH::getCurrentAngle(crossingAngle, crossType); // for the placement at +z (better make it const now)
    const double mirrorAngle = M_PI - rotateAngle;      // for the "mirrored" placement at -z
    // the "mirroring" in fact is done by a rotation of (almost) 180 degrees around the y-axis

    //------------------------------------------------------
    // construction of the elliptocone via helper functions
    //------------------------------------------------------

    const Cone outerCone{aOuterStart, bOuterStart, aOuterEnd, bOuterEnd};
    const Cone innerCone{aInnerStart, bInnerStart, aInnerEnd, bInnerEnd};
    // a cone with inner semi-axes = 0 has only two rings, should be a non-hollow solid
    const bool hasInner = (aInnerStart > 0 || bInnerStart > 0 || aInnerEnd > 0 || bInnerEnd > 0);

    // tessellated elliptical cone: outer (and, if given, inner) semi-axes between the end faces z = -zFace and
    // z = +zFace, with the transformation T from the frame of the cone to the frame of the volume; L is the half length of the cone
    auto flatCone = [&](const std::string& solidName, const Cone& outer, const Cone* inner, double L,
                        const Transform3D& T, double zFace) -> Solid {
      const Position planeStart(0, 0, -zFace), planeEnd(0, 0, +zFace), normal(0, 0, 1);
      auto ring = [&](const Cone& cone, const Position& plane) {
        return ECH::generatorRing(cone.a1, cone.b1, cone.a2, cone.b2, L, nSect, phi1, phi2, T, plane, normal);
      };
      std::vector<ECH::Vertex> inner1, inner2;
      ECH::Vertex axis1(0, 0, 0), axis2(0, 0, 0);
      // A zero bore is a solid cone, without a collapsed inner surface on the axis.
      if (inner && (inner->a1 != 0 || inner->b1 != 0 || inner->a2 != 0 || inner->b2 != 0)) {
        inner1 = ring(*inner, planeStart);
        inner2 = ring(*inner, planeEnd);
      } else {
        axis1 = ECH::axisPoint(L, T, planeStart, normal);
        axis2 = ECH::axisPoint(L, T, planeEnd, normal);
      }
      return ECH::constructTessSolid(solidName, ring(outer, planeStart), ring(outer, planeEnd), inner1, inner2, axis1,
                                     axis2, fullCircle);
    };

    switch (crossType) {
    case ODH::kCenter:
    case ODH::kUpstream:
    case ODH::kDnstream: {
      // a volume on the z-axis, on the upstream branch, or on the downstream branch
      Transform3D transformer, transmirror;

      if (rotationX == true) {
        // absolute transformations for the placement in the world, rotate over X
        transformer = Transform3D(RotationX(rotateAngle), RotateX(Position(0, 0, zPosition), rotateAngle));
        transmirror = Transform3D(RotationX(mirrorAngle), RotateX(Position(0, 0, zPosition), mirrorAngle));
      } else {
        // absolute transformations for the placement in the world
        transformer = Transform3D(RotationY(rotateAngle), RotateY(Position(0, 0, zPosition), rotateAngle));
        transmirror = Transform3D(RotationY(mirrorAngle), RotateY(Position(0, 0, zPosition), mirrorAngle));
      }

      // legacy: kept in case we go back to general traps
      if (shapeType == ECH::kGeneralTraps) {
        // an elliptical cone on the z-axis made of nSect general trapezoids

        // solids for the tube: hollow sectors
        std::vector<Solid> tubeSolid =
            ECH::constructGeneralTrapsWall(volName + "_solid", zHalf, nSect, aInnerStart, bInnerStart, aOuterStart,
                                           bOuterStart, aInnerEnd, bInnerEnd, aOuterEnd, bOuterEnd);

        for (int i = 0; i < nSect; ++i) {
          // tube consists of the material given in the XML
          Volume tubeLog0(volName + "_" + std::to_string(i), tubeSolid[i], material);
          Volume tubeLog1(volName + "_" + std::to_string(i), tubeSolid[i], material);
          if (isSensitive) {
            tubeLog0.setSensitiveDetector(sens);
            tubeLog1.setSensitiveDetector(sens);
          }
          tubeLog0.setVisAttributes(description, xmlMask.visStr());
          tubeLog1.setVisAttributes(description, xmlMask.visStr());

          // placement of the tube in the world, both at +z and -z
          PlacedVolume placed0 = envelope.placeVolume(tubeLog0, transformer);
          PlacedVolume placed1 = envelope.placeVolume(tubeLog1, transmirror);

          placed0.addPhysVolID("side", 1);
          placed0.addPhysVolID("layer", counter);
          placed1.addPhysVolID("side", -1);
          placed1.addPhysVolID("layer", counter);
        }

      } else {
        // an elliptical cone made of one tessellated solid

        // solid for the tube: a hollow cone (a solid one if the inner semi-axes are 0)
        Solid tubeSolid = flatCone(volName + "_solid", outerCone, hasInner ? &innerCone : nullptr, zHalf,
                                   Transform3D(), zHalf);

        // tube consists of the material given in the XML
        Volume tubeLog0(volName, tubeSolid, material);
        Volume tubeLog1(volName, tubeSolid, material);
        if (isSensitive) {
          tubeLog0.setSensitiveDetector(sens);
          tubeLog1.setSensitiveDetector(sens);
        }
        tubeLog0.setVisAttributes(description, xmlMask.visStr());
        tubeLog1.setVisAttributes(description, xmlMask.visStr());

        // placement of the tube in the world, both at +z and -z
        PlacedVolume placed0 = envelope.placeVolume(tubeLog0, transformer);
        PlacedVolume placed1 = envelope.placeVolume(tubeLog1, transmirror);

        placed0.addPhysVolID("side", 1);
        placed0.addPhysVolID("layer", counter);
        placed1.addPhysVolID("side", -1);
        placed1.addPhysVolID("layer", counter);
      }

    } break;

    case ODH::kPunchedCenter: {
      // a cone with two mandatory inner holes
      // (a solid elliptical cone of the mask material, with the holes as daughters of beam material)

      // just alias names denoting what is meant here (the database entries are "abused" in this case)
      const Cone upstreamPunch{aInnerStart, bInnerStart, aInnerStart, bInnerStart};
      const Cone dnstreamPunch{aInnerEnd, bInnerEnd, aInnerEnd, bInnerEnd};
      // Keep the existing minimum size, but reject a missing/degenerate hole instead of silently omitting it.
      if (!(std::isfinite(aInnerStart) && std::isfinite(bInnerStart) && std::isfinite(aInnerEnd) &&
            std::isfinite(bInnerEnd) && aInnerStart > 1e-6 && bInnerStart > 1e-6 && aInnerEnd > 1e-6 &&
            bInnerEnd > 1e-6)) {
        throw std::runtime_error("EllipToCone_Mask: PunchedCenterEll section '" + xmlSection.nameStr() +
                                 "' requires both upstream and downstream holes: aMin1, bMin1, aMin2 and bMin2 "
                                 "must be finite and greater than 1e-6 in internal length units");
      }

      // relative transformations of the holes in the volume
      Transform3D upstreamTransformer(RotationY(-crossingAngle), Position(zPosition * tan(-crossingAngle), 0, 0));
      Transform3D dnstreamTransformer(RotationY(+crossingAngle), Position(zPosition * tan(+crossingAngle), 0, 0));

      // absolute transformations for the final placement in the world (angles always equal zero and 180 deg)
      Transform3D placementTransformer(RotationY(rotateAngle), RotateY(Position(0, 0, zPosition), rotateAngle));
      Transform3D placementTransmirror(RotationY(mirrorAngle), RotateY(Position(0, 0, zPosition), mirrorAngle));

      // the main solid: a solid cone
      Solid wholeSolid = flatCone(volName + "_solid", outerCone, nullptr, zHalf, Transform3D(), zHalf);

      // tube consists of the mask material, with two daughters of vacuum
      Volume tubeLog0(volName + "_0", wholeSolid, material);
      Volume tubeLog1(volName + "_1", wholeSolid, material);
      if (isSensitive) {
        tubeLog0.setSensitiveDetector(sens);
        tubeLog1.setSensitiveDetector(sens);
      }
      tubeLog0.setVisAttributes(description, xmlMask.visStr());
      tubeLog1.setVisAttributes(description, xmlMask.visStr());

      // the holes can be asymmetric and therefore have to be created twice:
      // one time in the "right" way, another time in the "reverse" way, because the "mirroring"
      // rotation around the y-axis will not only exchange +z and -z, but also +x and -x
      // (the holes end exactly in the end faces of the tube)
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
      PlacedVolume placed0 = envelope.placeVolume(tubeLog0, placementTransformer);
      PlacedVolume placed1 = envelope.placeVolume(tubeLog1, placementTransmirror);

      placed0.addPhysVolID("side", 1);
      placed1.addPhysVolID("side", -1);
      placed0.addPhysVolID("layer", counter);
      placed1.addPhysVolID("layer", counter);

      break;
    }

    case ODH::kPunchedUpstream:
    case ODH::kPunchedDnstream: {
      // a volume on the upstream or downstream branch with two inner holes: one along its own axis and one at an angle
      // (a solid elliptical cone of the mask material, with the holes as daughters of beam material)

      // just alias names denoting what is meant here (the database entries are "abused" in this case)
      const Cone centerPunch = (crossType == ODH::kPunchedUpstream)
                                   ? Cone{aInnerStart, bInnerStart, aInnerStart, bInnerStart}
                                   : Cone{aInnerEnd, bInnerEnd, aInnerEnd, bInnerEnd};
      const Cone offsetPunch = (crossType == ODH::kPunchedDnstream)
                                   ? Cone{aInnerStart, bInnerStart, aInnerStart, bInnerStart}
                                   : Cone{aInnerEnd, bInnerEnd, aInnerEnd, bInnerEnd};
      const bool hasCenterPunch = (centerPunch.a1 > 0 && centerPunch.b1 > 0);
      const bool hasOffsetPunch = (offsetPunch.a1 > 0 && offsetPunch.b1 > 0);

      // relative transformations of the offset hole in the volume
      Transform3D punchTransformer(RotationY(-2 * rotateAngle), Position(zPosition * tan(-2 * rotateAngle), 0, 0));
      Transform3D punchTransmirror(RotationY(+2 * rotateAngle), Position(zPosition * tan(+2 * rotateAngle), 0, 0));

      // absolute transformations for the final placement in the world
      Transform3D placementTransformer(RotationY(rotateAngle), RotateY(Position(0, 0, zPosition), rotateAngle));
      Transform3D placementTransmirror(RotationY(mirrorAngle), RotateY(Position(0, 0, zPosition), mirrorAngle));

      // the main solid: a solid cone
      Solid wholeSolid = flatCone(volName + "_solid", outerCone, nullptr, zHalf, Transform3D(), zHalf);

      // tube consists of the mask material (will later have two daughters of vacuum)
      Volume tubeLog0(volName + "_0", wholeSolid, material);
      Volume tubeLog1(volName + "_1", wholeSolid, material);
      if (isSensitive) {
        tubeLog0.setSensitiveDetector(sens);
        tubeLog1.setSensitiveDetector(sens);
      }
      tubeLog0.setVisAttributes(description, xmlMask.visStr());
      tubeLog1.setVisAttributes(description, xmlMask.visStr());

      // the offset holes can be asymmetric and therefore have to be created twice:
      // one time in the "right" way, another time in the "reverse" way, because the "mirroring"
      // rotation around the y-axis will not only exchange +z and -z, but also +x and -x
      // (the holes end exactly in the end faces of the tube)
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
      PlacedVolume placed0 = envelope.placeVolume(tubeLog0, placementTransformer);
      PlacedVolume placed1 = envelope.placeVolume(tubeLog1, placementTransmirror);

      placed0.addPhysVolID("side", 1);
      placed1.addPhysVolID("side", -1);
      placed0.addPhysVolID("layer", counter);
      placed1.addPhysVolID("layer", counter);

      break;
    }

    case ODH::kUpDnstream: {
      // the upstream AND the downstream branch built together as one solid, so that the two walls
      // are merged where they intersect near the crossing (instead of two overlapping cones):
      //   U(r) = union of the upstream and the downstream solid cones of semi-axes r
      // The volume is U(outer) of the mask material and the beam material U(inner) is its daughter (the two bores), so no
      // subtraction is needed.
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
      if (aInnerStart != aOuterStart || bInnerStart != bOuterStart || aInnerEnd != aOuterEnd ||
          bInnerEnd != bOuterEnd) {

        // solid for the object without bore: boolean union of the two solid cones
        Solid outerSolid = flatCone(volName + "_solid", outerCone, nullptr, zHalf, Transform3D(), zHalf);
        UnionSolid wholeSolid(outerSolid, outerSolid, dnInUpFrame);

        // the wall consists of the material given in the XML
        Volume wallLog0(volName + "_wall_0", wholeSolid, material);
        Volume wallLog1(volName + "_wall_1", wholeSolid, material);
        if (isSensitive) {
          wallLog0.setSensitiveDetector(sens);
          wallLog1.setSensitiveDetector(sens);
        }
        wallLog0.setVisAttributes(description, xmlMask.visStr());
        wallLog1.setVisAttributes(description, xmlMask.visStr());

        // the two bores (the two solid inner cones) consist of vacuum, as daughters of the wall
        if (hasInner) {
          Solid innerSolid = flatCone(volName + "_bore_solid", innerCone, nullptr, zHalf, Transform3D(), zHalf);
          UnionSolid boreSolid(innerSolid, innerSolid, dnInUpFrame);

          Volume vacLog0(volName + "_vac_0", boreSolid, coreMaterial);
          Volume vacLog1(volName + "_vac_1", boreSolid, coreMaterial);
          vacLog0.setVisAttributes(description, "VacVis");
          vacLog1.setVisAttributes(description, "VacVis");
          wallLog0.placeVolume(vacLog0, Transform3D());
          wallLog1.placeVolume(vacLog1, Transform3D());
        }

        // placement of the wall at +/-z
        PlacedVolume placed0 = envelope.placeVolume(wallLog0, placementTransformer);
        PlacedVolume placed1 = envelope.placeVolume(wallLog1, placementTransmirror);
        placed0.addPhysVolID("side", 1);
        placed1.addPhysVolID("side", -1);
        placed0.addPhysVolID("layer", counter);
        placed1.addPhysVolID("layer", counter);
      }
      break;
    }

    default: {
      throw std::runtime_error(" EllipToCone_Mask_o1_v01_geo.cpp : crossing type not supported (fatal failure) !! ??  ");
    }

    } // end switch

  } // for all xmlSections

  //--------------------------------------
  Volume mother = description.pickMotherVolume(tube);
  PlacedVolume pv(mother.placeVolume(envelope));
  pv.addPhysVolID("system", xmlMask.id()); //.addPhysVolID("side", 0 ) ;

  tube.setVisAttributes(description, xmlMask.visStr(), envelope);

  tube.setPlacement(pv);

  return tube;
}
DECLARE_DETELEMENT(EllipToCone_Mask_o1_v01, create_detector)
