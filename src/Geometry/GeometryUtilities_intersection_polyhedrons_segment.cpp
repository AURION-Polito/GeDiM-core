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
  GeometryUtilities::IntersectionPolyhedronsSegmentResult GeometryUtilities::IntersectionPolyhedronsSegment(
      const std::vector<Gedim::GeometryUtilities::Polyhedron> &polyhedrons,
      const std::vector<std::vector<Eigen::MatrixXd>> &polyhedronsFaceVertices,
      const std::vector<std::vector<Eigen::MatrixXd>> &polyhedronsFaceRotatedVertices,
      const std::vector<std::vector<Eigen::Vector3d>> &polyhedronsFaceNormals,
      const std::vector<std::vector<bool>> &polyhedronsFaceNormalDirections,
      const std::vector<std::vector<Eigen::Vector3d>> &polyhedronsFaceTranslations,
      const std::vector<std::vector<Eigen::Matrix3d>> &polyhedronsFaceRotationMatrices,
      const Eigen::Vector3d &segmentOrigin,
      const Eigen::Vector3d &segmentTangent) const
  {
    IntersectionPolyhedronsSegmentResult result;

    for (unsigned int i = 0; i < polyhedrons.size(); ++i)
    {
      const auto origin_polyhedron_position = PointPolyhedronPosition(segmentOrigin,
                                                                      polyhedrons.at(i).Faces,
                                                                      polyhedronsFaceVertices.at(i),
                                                                      polyhedronsFaceRotatedVertices.at(i),
                                                                      polyhedronsFaceNormals.at(i),
                                                                      polyhedronsFaceNormalDirections.at(i),
                                                                      polyhedronsFaceTranslations.at(i),
                                                                      polyhedronsFaceRotationMatrices.at(i));

      switch (origin_polyhedron_position.Type)
      {
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::BorderVertex:
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::BorderEdge:
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::BorderFace:
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::Outside:
          break;
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::Inside:
        {
          Gedim::GeometryUtilities::IntersectionPolyhedronsSegmentResult::IntersectionPoint point;
          point.Cell3DIndices.reserve(polyhedrons.size());
          point.Cell3DIndices.push_back(i);
          result.Points.insert(std::make_pair(0.0,
                                              point));
        }
          break;
        default:
          throw std::runtime_error("origin position not managed");
      }

      const auto end_polyhedron_position = PointPolyhedronPosition(segmentOrigin + segmentTangent,
                                                                   polyhedrons.at(i).Faces,
                                                                   polyhedronsFaceVertices.at(i),
                                                                   polyhedronsFaceRotatedVertices.at(i),
                                                                   polyhedronsFaceNormals.at(i),
                                                                   polyhedronsFaceNormalDirections.at(i),
                                                                   polyhedronsFaceTranslations.at(i),
                                                                   polyhedronsFaceRotationMatrices.at(i));

      switch (end_polyhedron_position.Type)
      {
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::BorderVertex:
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::BorderEdge:
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::BorderFace:
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::Outside:
          break;
        case Gedim::GeometryUtilities::PointPolyhedronPositionResult::Types::Inside:
        {
          Gedim::GeometryUtilities::IntersectionPolyhedronsSegmentResult::IntersectionPoint point;
          point.Cell3DIndices.reserve(polyhedrons.size());
          point.Cell3DIndices.push_back(i);
          result.Points.insert(std::make_pair(1.0,
                                              point));
        }
          break;
        default:
          throw std::runtime_error("origin position not managed");
      }

      const auto intersection_line = IntersectionPolyhedronLine(polyhedrons.at(i).Vertices,
                                                                polyhedrons.at(i).Edges,
                                                                polyhedrons.at(i).Faces,
                                                                polyhedronsFaceRotatedVertices.at(i),
                                                                polyhedronsFaceNormals.at(i),
                                                                polyhedronsFaceNormalDirections.at(i),
                                                                polyhedronsFaceTranslations.at(i),
                                                                polyhedronsFaceRotationMatrices.at(i),
                                                                segmentTangent,
                                                                segmentOrigin);

      switch (intersection_line.Type)
      {
        case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::Types::None:
          continue;
        case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::Types::OneIntersection:
        case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::Types::TwoIntersections:
        case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::Types::MultipleIntersections:
          break;
        default:
          throw std::runtime_error("intersection line not managed");
      }

      const auto intersection_segment = IntersectionPolyhedronSegment(polyhedrons.at(i).Vertices,
                                                                      polyhedrons.at(i).Edges,
                                                                      polyhedrons.at(i).Faces,
                                                                      intersection_line);

      switch (intersection_segment.Type)
      {
        case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::Types::None:
          continue;
        case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::Types::OneIntersection:
        case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::Types::TwoIntersections:
        case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::Types::MultipleIntersections:
          break;
        default:
          throw std::runtime_error("intersection segment not managed");
      }

      for (const auto& intersection : intersection_segment.LineIntersections)
      {
        switch (intersection.PolyhedronType)
        {
          case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::LineIntersection::Types::OnVertex:
            break;
          case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::LineIntersection::Types::OnEdge:
          {
            const auto edge_int = intersection_segment.PolyhedronEdgeIntersections.at(intersection.PolyhedronIndex);
            switch (edge_int.Type)
            {
              case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::MultipleIntersection:
                continue;
              case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::SingleIntersection:
                break;
              case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::NoIntersection:
              case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::PolyhedronEdgeIntersection::Types::Unknown:
                throw std::runtime_error("Error in edge intersection");
              default:
                throw std::runtime_error("Edge intersection not managed");
            }
          }
            break;
          case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::LineIntersection::Types::OnFace:
          {
            const auto face_int = intersection_segment.PolyhedronFaceIntersections.at(intersection.PolyhedronIndex);
            switch (face_int.Type)
            {
              case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::MultipleIntersection:
                continue;
              case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::SingleIntersection:
                break;
              case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::NoIntersection:
              case Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::PolyhedronFaceIntersection::Types::Unknown:
                throw std::runtime_error("Error in face intersection");
              default:
                throw std::runtime_error("Face intersection not managed");
            }
          }
            break;
          default:
            throw std::runtime_error("intersection segment type not managed");
        }

        bool already_found = false;
        for (auto& coord : result.Points)
        {
          if (AreValuesEqual(intersection.CurvilinearCoordinate,
                             coord.first,
                             Tolerance1D()))
          {
            already_found = true;
            coord.second.Cell3DIndices.push_back(i);
            break;
          }
        }

        if (already_found)
          continue;

        Gedim::GeometryUtilities::IntersectionPolyhedronsSegmentResult::IntersectionPoint point;
        point.Cell3DIndices.reserve(polyhedrons.size());
        point.Cell3DIndices.push_back(i);
        result.Points.insert(std::make_pair(intersection.CurvilinearCoordinate,
                                            point));
      }
    }

    for (auto& point : result.Points)
    {
      point.second.Cell3DIndices.shrink_to_fit();

      std::sort(point.second.Cell3DIndices.begin(),
                point.second.Cell3DIndices.end());
    }

    if (result.Points.size() > 0)
    {
      result.Segments.reserve(result.Points.size() - 1);
      for (auto it = result.Points.begin(); it != result.Points.end(); ++it)
      {
        auto next = std::next(it);

        if (next == result.Points.end())
          break;

        const auto& currentValue = it->second;
        const auto& nextValue = next->second;

        Gedim::GeometryUtilities::IntersectionPolyhedronsSegmentResult::IntersectionSegment segment;

        std::set_intersection(
              currentValue.Cell3DIndices.begin(), currentValue.Cell3DIndices.end(),
              nextValue.Cell3DIndices.begin(), nextValue.Cell3DIndices.end(),
              std::back_inserter(segment.Cell3DIndices)
              );

        segment.Points = { it->first, next->first };
        result.Segments.push_back(segment);
      }
      result.Segments.shrink_to_fit();
    }

    return result;
  }
  // ***************************************************************************
} // namespace Gedim
