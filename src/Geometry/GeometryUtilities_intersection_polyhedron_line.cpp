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

#include "fstream"

namespace Gedim
{
  // ***************************************************************************
  GeometryUtilities::IntersectionPolyhedronLineResult GeometryUtilities::IntersectionPolyhedronLine(
      const Eigen::MatrixXd &polyhedronVertices,
      const Eigen::MatrixXi &polyhedronEdges,
      const std::vector<Eigen::MatrixXi> &polyhedronFaces,
      const std::vector<Eigen::MatrixXd> &polyhedronFaceRotatedVertices,
      const std::vector<Eigen::Vector3d> &polyhedronFaceNormals,
      const std::vector<bool> &polyhedronFaceNormalDirections,
      const std::vector<Eigen::Vector3d> &polyhedronFaceTranslations,
      const std::vector<Eigen::Matrix3d> &polyhedronFaceRotationMatrices,
      const Eigen::Vector3d &lineTangent,
      const Eigen::Vector3d &lineOrigin) const
  {
    IntersectionPolyhedronLineResult result;

    const double line_squared_norm = lineTangent.squaredNorm();

    const unsigned int numPolyhedronVertices = polyhedronVertices.cols();
    const unsigned int numPolyhedronEdges = polyhedronEdges.cols();
    const unsigned int numPolyhedronFaces = polyhedronFaces.size();

    bool multiple_intersection = false;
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
                                             lineTangent,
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
        multiple_intersection = true;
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

      const auto single_intersection = intersection.FirstSegmentIntersections.at(0);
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
                                               lineTangent,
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
      unsigned int face_vertex_num_intersections = 0;
      for (unsigned int f_v = 0; f_v < polyhedronFaces.at(i).cols(); ++f_v)
      {
        switch (result.PolyhedronVertexIntersections.at(polyhedronFaces.at(i)(0, f_v)).Type)
        {
          case IntersectionPolyhedronLineResult::PolyhedronVertexIntersection::Types::NoIntersection:
            continue;
          case IntersectionPolyhedronLineResult::PolyhedronVertexIntersection::Types::Intersection:
            face_vertex_num_intersections++;
            continue;
          default:
            throw std::runtime_error("Intersection face vertex type not managed");
        }
      }

      if (face_vertex_num_intersections > 1)
      {
        result.PolyhedronFaceIntersections.at(i).Type =
            IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::MultipleIntersection;
        result.PolyhedronFaceIntersections.at(i).LineIntersectionIndex = 0;
        multiple_intersection = true;
        continue;
      }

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
        result.PolyhedronFaceIntersections.at(i).Type =
            IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::MultipleIntersection;
        result.PolyhedronFaceIntersections.at(i).LineIntersectionIndex = 0;
        multiple_intersection = true;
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
        case IntersectionSegmentPlaneResult::Types::MultipleIntersections:
          continue;
        case IntersectionSegmentPlaneResult::Types::SingleIntersection:
          break;
        default:
          throw std::runtime_error("Intersection plane type not managed");
      }

      const auto& single_intersection = intersection.SingleIntersection;
      const Eigen::Vector3d intersection_coordinate = lineOrigin +
                                                      single_intersection.CurvilinearCoordinate *
                                                      lineTangent;

      const Eigen::Vector3d intersection_coordinate_2D =
          RotatePointsFrom3DTo2D(intersection_coordinate,
                                 polyhedronFaceRotationMatrices.at(i).transpose(),
                                 polyhedronFaceTranslations.at(i));

      const auto point_face_position = PointPolygonPosition_RayCasting(intersection_coordinate_2D,
                                                                       polyhedronFaceRotatedVertices.at(i));

      switch (point_face_position.Type)
      {
        case Gedim::GeometryUtilities::PointPolygonPositionResult::Types::BorderVertex:
        case Gedim::GeometryUtilities::PointPolygonPositionResult::Types::BorderEdge:
          continue;
        case Gedim::GeometryUtilities::PointPolygonPositionResult::Types::Inside:
        {
          result.PolyhedronFaceIntersections.at(i).Type =
              IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::SingleIntersection;
          result.PolyhedronFaceIntersections.at(i).LineIntersectionIndex = result.LineIntersections.size();

          result.LineIntersections.push_back({
                                               IntersectionPolyhedronLineResult::LineIntersection::Types::OnFace,
                                               i,
                                               single_intersection.CurvilinearCoordinate
                                             });

        }
          break;
        case Gedim::GeometryUtilities::PointPolygonPositionResult::Types::Outside:
          continue;
        case Gedim::GeometryUtilities::PointPolygonPositionResult::Types::Unknown:
          throw std::runtime_error("Position point face type error");
        default:
          throw std::runtime_error("Position point face type not managed");
      }
    }

    result.LineIntersections.shrink_to_fit();

    if (multiple_intersection)
      result.Type = IntersectionPolyhedronLineResult::Types::MultipleIntersections;
    else if (result.LineIntersections.size() == 0)
      result.Type = IntersectionPolyhedronLineResult::Types::None;
    else if (result.LineIntersections.size() == 1)
      result.Type = IntersectionPolyhedronLineResult::Types::OneIntersection;
    else if (result.LineIntersections.size() == 2)
      result.Type = IntersectionPolyhedronLineResult::Types::TwoIntersections;

    return result;
  }
  // ***************************************************************************
} // namespace Gedim
