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
  GeometryUtilities::IntersectionPolyhedronLineResult GeometryUtilities::IntersectionPolyhedronSegment(
    const Eigen::MatrixXd &polyhedronVertices,
    const Eigen::MatrixXi &polyhedronEdges,
    const std::vector<Eigen::MatrixXi> &polyhedronFaces,
    const IntersectionPolyhedronLineResult &polyhedronLineIntersections) const
{
    IntersectionPolyhedronLineResult result;

    const unsigned int numIntersLine = polyhedronLineIntersections.LineIntersections.size();

    result.PolyhedronVertexIntersections.resize(polyhedronVertices.size());
    result.PolyhedronEdgeIntersections.resize(polyhedronEdges.size());
    result.PolyhedronFaceIntersections.resize(polyhedronFaces.size());
    result.LineIntersections.reserve(numIntersLine);

    for (unsigned int i = 0; i < numIntersLine; i++)
    {
        const auto& line_intersection = polyhedronLineIntersections.LineIntersections.at(i);

        if ((CompareValues(line_intersection.CurvilinearCoordinate, 1.0, Tolerance1D()) ==
                 CompareTypes::FirstBeforeSecond ||
             CompareValues(line_intersection.CurvilinearCoordinate, 1.0, Tolerance1D()) ==
                 CompareTypes::Coincident) &&
            (CompareValues(line_intersection.CurvilinearCoordinate, 0.0, Tolerance1D()) ==
                 CompareTypes::SecondBeforeFirst ||
             CompareValues(line_intersection.CurvilinearCoordinate, 0.0, Tolerance1D()) ==
                 CompareTypes::Coincident))
        {
            Gedim::GeometryUtilities::IntersectionPolyhedronLineResult::LineIntersection segment_intersection;

            segment_intersection.CurvilinearCoordinate = line_intersection.CurvilinearCoordinate;
            segment_intersection.PolyhedronType = line_intersection.PolyhedronType;
            const unsigned int polIndex = line_intersection.PolyhedronIndex;
            segment_intersection.PolyhedronIndex = polIndex;

            if (segment_intersection.PolyhedronType ==
                IntersectionPolyhedronLineResult::LineIntersection::Types::OnVertex)
            {
                result.PolyhedronVertexIntersections[polIndex].Type =
                    IntersectionPolyhedronLineResult::PolyhedronVertexIntersection::Types::Intersection;
                result.PolyhedronVertexIntersections[polIndex].LineIntersectionIndex = result.LineIntersections.size();
            }
            else if (segment_intersection.PolyhedronType ==
                     IntersectionPolyhedronLineResult::LineIntersection::Types::OnEdge)
            {
              const auto original_edge_intersection = polyhedronLineIntersections.PolyhedronEdgeIntersections.at(polIndex);
                result.PolyhedronEdgeIntersections[polIndex].Type = original_edge_intersection.Type;
                result.PolyhedronEdgeIntersections[polIndex].LineIntersectionIndex = result.LineIntersections.size();
            }
            else if (segment_intersection.PolyhedronType ==
                     IntersectionPolyhedronLineResult::LineIntersection::Types::OnFace)
            {
              const auto original_face_intersection = polyhedronLineIntersections.PolyhedronFaceIntersections.at(polIndex);
                result.PolyhedronFaceIntersections[polIndex].Type = original_face_intersection.Type;
                result.PolyhedronFaceIntersections[polIndex].LineIntersectionIndex = result.LineIntersections.size();
            }

            result.LineIntersections.push_back(segment_intersection);
        }
    }

    result.LineIntersections.shrink_to_fit();

    if (result.LineIntersections.size() == 0)
        result.Type = IntersectionPolyhedronLineResult::Types::None;
    else if (result.LineIntersections.size() == 1 &&
             result.LineIntersections.size() == numIntersLine)
      result.Type = polyhedronLineIntersections.Type;
    else if (result.LineIntersections.size() == 1)
        result.Type = IntersectionPolyhedronLineResult::Types::OneIntersection;
    else if (result.LineIntersections.size() == 2)
        result.Type = IntersectionPolyhedronLineResult::Types::TwoIntersections;

    return result;
}
// ***************************************************************************

} // namespace Gedim
