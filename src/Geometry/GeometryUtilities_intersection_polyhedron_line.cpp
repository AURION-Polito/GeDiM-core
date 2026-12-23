// _LICENSE_HEADER_
//
// Copyright (C) 2019 - 2025.
// Terms register on the GPL-3.0 license.
//
// This file can be redistributed and/or modified under the license terms.
//
// See top level LICENSE file for more details.
//
// This file can be used citing references in CITATION.cff file.

#include "CommonUtilities.hpp"
#include "GeometryUtilities.hpp"

namespace Gedim
{
  // ***************************************************************************
  GeometryUtilities::IntersectionPolyhedronLineResult GeometryUtilities::IntersectionPolyhedronLine(
      const Eigen::MatrixXd &polyhedronVertices,
      const Eigen::MatrixXi &polyhedronEdges,
      const std::vector<Eigen::MatrixXi> &polyhedronFaces,
      const std::vector<Eigen::Vector3d> &polyhedronFaceNormals,
      const std::vector<bool> &polyhedronFaceNormalDirections,
      const Eigen::Vector3d &lineTangent,
      const Eigen::Vector3d &lineOrigin) const
  {
    IntersectionPolyhedronLineResult result;

    const double line_squared_norm = lineTangent.squaredNorm();

    const unsigned int numPolyhedronVertices = polyhedronVertices.cols();
    const unsigned int numPolyhedronEdges = polyhedronEdges.cols();
    const unsigned int numPolyhedronFaces = polyhedronFaces.size();

    result.PolyhedronVertexIntersections.resize(numPolyhedronVertices);
    result.PolyhedronEdgeIntersections.resize(numPolyhedronEdges);
    result.PolyhedronFaceIntersections.resize(numPolyhedronFaces);
    result.LineIntersections.reserve(2);

    for (auto &vertexIntersection : result.PolyhedronVertexIntersections)
    {
      vertexIntersection.Type = IntersectionPolyhedronLineResult::PolyhedronVertexIntersection::Types::NoIntersection;
      vertexIntersection.LineIntersectionIndex = 0;
    }
    for (auto &edgeIntersection : result.PolyhedronEdgeIntersections)
    {
      edgeIntersection.Type = IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::NoIntersection;
      edgeIntersection.LineIntersectionIndex = 0;
    }
    for (auto &faceIntersection : result.PolyhedronFaceIntersections)
    {
      faceIntersection.Type = IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::NoIntersection;
      faceIntersection.LineIntersectionIndex = 0;
    }

    for (unsigned int i = 0; i < numPolyhedronVertices; i++)
    {
      const Eigen::Vector3d vertex = polyhedronVertices.col(i);

      if (IsPointOnLine(vertex,
                        lineOrigin,
                        lineTangent,
                        lineTangent.squaredNorm()))
      {
        result.PolyhedronVertexIntersections.at(i).Type =
            IntersectionPolyhedronLineResult::PolyhedronVertexIntersection::Types::Intersection;
        result.PolyhedronVertexIntersections.at(i).LineIntersectionIndex = result.LineIntersections.size();

        result.LineIntersections.push_back({
                                             IntersectionPolyhedronLineResult::LineIntersection::Types::OnVertex,
                                             i,
                                             PointLineCurvilinearCoordinate(vertex,
                                             lineOrigin,
                                             lineOrigin,
                                             line_squared_norm)
                                           });
      }
    }

    const Eigen::Vector3d line_end = lineOrigin + lineTangent;

    for (unsigned int i = 0; i < numPolyhedronEdges; i++)
    {
      const unsigned int edge_origin_id = polyhedronEdges(0, i);
      const unsigned int edge_end_id = polyhedronEdges(1, i);

      if (result.PolyhedronVertexIntersections.at(edge_origin_id).Type ==
          IntersectionPolyhedronLineResult::PolyhedronVertexIntersection::Types::Intersection &&
          result.PolyhedronVertexIntersections.at(edge_end_id).Type ==
          IntersectionPolyhedronLineResult::PolyhedronVertexIntersection::Types::Intersection)
      {
        result.PolyhedronEdgeIntersections.at(i).Type =
            IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::MultipleIntersection;
        result.PolyhedronEdgeIntersections.at(i).LineIntersectionIndex = 0;
        continue;
      }

      const Eigen::Vector3d edgeOrigin = polyhedronVertices.col(edge_origin_id);
      const Eigen::Vector3d edgeEnd = polyhedronVertices.col(edge_end_id);

      const auto intersection = IntersectionSegmentSegment(edgeOrigin,
                                                           edgeEnd,
                                                           lineOrigin,
                                                           line_end);

      switch (intersection.IntersectionLinesType)
      {
        case IntersectionSegmentSegmentResult::IntersectionLineTypes::OnDifferentPlanes:
          continue;
        case IntersectionSegmentSegmentResult::IntersectionLineTypes::CoPlanarParallel:
        case IntersectionSegmentSegmentResult::IntersectionLineTypes::CoPlanarIntersecting:
          break;
        default:
          throw std::runtime_error("Intersection line type not managed");
      }

      switch (intersection.IntersectionSegmentsType)
      {
        case IntersectionSegmentSegmentResult::IntersectionSegmentTypes::MultipleIntersections:
          throw std::runtime_error("Impossible situation on edge");
        case IntersectionSegmentSegmentResult::IntersectionSegmentTypes::NoIntersection:
          continue;
        case IntersectionSegmentSegmentResult::IntersectionSegmentTypes::SingleIntersection:
          break;
        default:
          throw std::runtime_error("Intersection segment type not managed");
      }

      const auto single_intersection = intersection.SecondSegmentIntersections.at(0);
      switch (single_intersection.Type)
      {
        case Gedim::GeometryUtilities::PointSegmentPositionTypes::LeftTheSegment:
        case Gedim::GeometryUtilities::PointSegmentPositionTypes::RightTheSegment:
        case Gedim::GeometryUtilities::PointSegmentPositionTypes::Unknown:
          throw std::runtime_error("Intersection segment position error");
        case Gedim::GeometryUtilities::PointSegmentPositionTypes::OnSegmentLineBeforeOrigin:
        case Gedim::GeometryUtilities::PointSegmentPositionTypes::OnSegmentOrigin:
        case Gedim::GeometryUtilities::PointSegmentPositionTypes::OnSegmentEnd:
        case Gedim::GeometryUtilities::PointSegmentPositionTypes::OnSegmentLineAfterEnd:
          continue;
        case Gedim::GeometryUtilities::PointSegmentPositionTypes::InsideSegment:
        {
          result.PolyhedronEdgeIntersections.at(i).Type =
              IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::SingleIntersection;
          result.PolyhedronEdgeIntersections.at(i).LineIntersectionIndex = result.LineIntersections.size();

          const Eigen::Vector3d intersection_coordinate = edgeOrigin +
                                                          single_intersection.CurvilinearCoordinate *
                                                          (edgeEnd - edgeOrigin);

          result.LineIntersections.push_back({
                                               IntersectionPolyhedronLineResult::LineIntersection::Types::OnEdge,
                                               i,
                                               PointLineCurvilinearCoordinate(intersection_coordinate,
                                               lineOrigin,
                                               lineOrigin,
                                               line_squared_norm)
                                             });
        }
          break;
        default:
          throw std::runtime_error("Intersection segment position not managed");
      }
    }

    for (unsigned int i = 0; i < numPolyhedronFaces; i++)
    {
      bool line_on_face = false;
      unsigned int face_edge_num_intersections = 0;
      for (unsigned int f_e = 0; f_e < polyhedronFaces.at(i).cols(); ++f_e)
      {
        switch (result.PolyhedronEdgeIntersections.at(polyhedronFaces.at(i)(1, f_e)).Type)
        {
          case IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::NoIntersection:
            continue;
          case IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::SingleIntersection:
            face_edge_num_intersections++;
            continue;
          case IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::MultipleIntersection:
            line_on_face = true;
            continue;
          default:
            throw std::runtime_error("Intersection face edge type not managed");
        }
      }

      if (!line_on_face &&
          face_edge_num_intersections == 1)
        continue;

      if (line_on_face ||
          face_edge_num_intersections > 1)
      {
        result.PolyhedronEdgeIntersections.at(i).Type =
            IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::MultipleIntersection;
        result.PolyhedronEdgeIntersections.at(i).LineIntersectionIndex = 0;
        continue;
      }

      const Eigen::Vector3d planeOrigin = polyhedronVertices.col(polyhedronFaces.at(i)(0, 0));
      const Eigen::Vector3d planeNormal = polyhedronFaceNormalDirections.at(i) ?
                                            polyhedronFaceNormals.at(i) :
                                            -polyhedronFaceNormals.at(i);

      const auto intersection = IntersectionSegmentPlane(lineOrigin,
                                                         line_end,
                                                         planeNormal,
                                                         planeOrigin);

      switch (intersection.Type)
      {
        case IntersectionSegmentPlaneResult::Types::NoIntersection:
          continue;
        case IntersectionSegmentPlaneResult::Types::MultipleIntersections:
          throw std::runtime_error("Impossible situation on face");
        case IntersectionSegmentPlaneResult::Types::SingleIntersection:
          break;
        default:
          throw std::runtime_error("Intersection plane type not managed");
      }

      const auto& single_intersection = intersection.SingleIntersection;
      const Eigen::Vector3d intersection_coordinate = lineOrigin +
                                                      single_intersection.CurvilinearCoordinate *
                                                      lineTangent;

      // HERE Rotate polygon and intersection point ot 2D and run PointPolygonPosition
      PointPolygonPosition();

      Eigen::Vector3d inters;
      double c;
      if (r.Type == IntersectionSegmentPlaneResult::Types::SingleIntersection)
      {
        // salvo la coord curvilinea
        c = r.SingleIntersection.CurvilinearCoordinate;
        // calcolo le coordinate di intersezione
        inters = lineOrigin + c * (s2 - lineOrigin);
      }
      else
      {
        c = 0.0;
        inters = lineOrigin;
      }

      // controllo se l'intersezione è interna alla faccia
      flag = false; // se è interna diventa true

      PointPlanePositionTypes type = PointPlanePosition(PointPlaneDistance(inters, planeNormal, planeOrigin));
      if (type == PointPlanePositionTypes::OnPlane)
      {
        if ((CompareValues(inters(0), polyhedronVertices(0, 0), Tolerance1D()) == CompareTypes::SecondBeforeFirst ||
             CompareValues(inters(0), polyhedronVertices(0, 0), Tolerance1D()) == CompareTypes::Coincident) &&
            (CompareValues(inters(0), polyhedronVertices(0, 1), Tolerance1D()) == CompareTypes::FirstBeforeSecond ||
             CompareValues(inters(0), polyhedronVertices(0, 1), Tolerance1D()) == CompareTypes::Coincident) &&
            (CompareValues(inters(1), polyhedronVertices(1, 0), Tolerance1D()) == CompareTypes::SecondBeforeFirst ||
             CompareValues(inters(1), polyhedronVertices(1, 0), Tolerance1D()) == CompareTypes::Coincident) &&
            (CompareValues(inters(1), polyhedronVertices(1, 3), Tolerance1D()) == CompareTypes::FirstBeforeSecond ||
             CompareValues(inters(1), polyhedronVertices(1, 3), Tolerance1D()) == CompareTypes::Coincident) &&
            (CompareValues(inters(2), polyhedronVertices(2, 0), Tolerance1D()) == CompareTypes::SecondBeforeFirst ||
             CompareValues(inters(2), polyhedronVertices(2, 0), Tolerance1D()) == CompareTypes::Coincident) &&
            (CompareValues(inters(2), polyhedronVertices(2, 4), Tolerance1D()) == CompareTypes::FirstBeforeSecond ||
             CompareValues(inters(2), polyhedronVertices(2, 4), Tolerance1D()) == CompareTypes::Coincident))

          flag = true;
      }

      bool intGiaPresente = false;
      for (unsigned int k = 0; k < coordCurv.size(); k++)
      {
        if (AreValuesEqual(coordCurv[k], max * c, Tolerance1D()))
          intGiaPresente = true;
      }

      if (flag && !intGiaPresente)
      {
        result.LineIntersections[numberOfIntersections].CurvilinearCoordinate = max * c;
        coordCurv.push_back(max * c);
        result.LineIntersections[numberOfIntersections].PolyhedronType =
            IntersectionPolyhedronLineResult::LineIntersection::Types::OnFace;
        result.LineIntersections[numberOfIntersections].PolyhedronIndex = i;

        result.PolyhedronFaceIntersections[i].Type =
            IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::Intersection;
        result.PolyhedronFaceIntersections[i].LineIntersectionIndex = numberOfIntersections;

        numberOfIntersections++;
      }
    }

    if (numberOfIntersections == 0)
      result.Type = IntersectionPolyhedronLineResult::Types::None;
    else if (numberOfIntersections == 1)
      result.Type = IntersectionPolyhedronLineResult::Types::OneIntersection;
    else if (numberOfIntersections == 2)
      result.Type = IntersectionPolyhedronLineResult::Types::TwoIntersections;

    result.LineIntersections.shrink_to_fit();

    return result;
  }
  // ***************************************************************************
} // namespace Gedim
