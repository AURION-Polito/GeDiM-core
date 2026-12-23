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
GeometryUtilities::IntersectionPolyhedronPlaneResult GeometryUtilities::IntersectionPolyhedronPlane(
    const Eigen::MatrixXd &polyhedronVertices,
    const Eigen::MatrixXi &polyhedronEdges,
    const std::vector<Eigen::MatrixXi> &polyhedronFaces,
    const Eigen::Vector3d &planeNormal,
    const Eigen::Vector3d &planeOrigin,
    const Eigen::Matrix3d &planeRotationMatrix,
    const Eigen::Vector3d &planeTranslation) const
{
    GeometryUtilities::IntersectionPolyhedronPlaneResult result;

    // check if plane normal is normalized
    assert(CompareValues(planeNormal.norm(), 1.0, Tolerance1D()) == CompareTypes::Coincident);

    unsigned int numberOfIntersections = 0;
    const unsigned int numPolyhedronVertices = polyhedronVertices.cols();
    const unsigned int numPolyhedronEdges = polyhedronEdges.cols();
    const unsigned int numPolyhedronFaces = polyhedronFaces.size();

    std::list<GeometryUtilities::IntersectionPolyhedronPlaneResult::Intersection> intersectionsList;
    std::list<Eigen::Vector3d> intersectionCoordinates;

    result.VertexIntersections.resize(numPolyhedronVertices);
    result.EdgeIntersections.resize(numPolyhedronEdges);
    result.FaceIntersections.resize(numPolyhedronFaces);

    for (auto &faceIntersection : result.FaceIntersections)
        faceIntersection.Type = Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::FaceIntersection::Types::NoIntersection;

    for (unsigned int v = 0; v < numPolyhedronVertices; v++)
    {
        const Eigen::Vector3d vertex = polyhedronVertices.col(v);

        auto &vertex_intersection = result.VertexIntersections.at(v);
        vertex_intersection.PlanePosition = PointPlanePosition(PointPlaneDistance(vertex, planeNormal, planeOrigin));
        switch (vertex_intersection.PlanePosition)
        {
        case PointPlanePositionTypes::Negative:
        case PointPlanePositionTypes::Positive:
            vertex_intersection.Type =
                Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::NoIntersection;
            break;
        case PointPlanePositionTypes::OnPlane: {
            vertex_intersection.Type =
                Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Intersection;
            numberOfIntersections++;

            intersectionsList.push_back(GeometryUtilities::IntersectionPolyhedronPlaneResult::Intersection());
            intersectionCoordinates.push_back(vertex);
            GeometryUtilities::IntersectionPolyhedronPlaneResult::Intersection &intersection = intersectionsList.back();
            intersection.Type = GeometryUtilities::IntersectionPolyhedronPlaneResult::Intersection::Types::Vertex;
            intersection.VertexId = v;
        }
        break;
        default:
            throw std::runtime_error("Unknown vertex plane position");
        }
    }

    for (unsigned int e = 0; e < numPolyhedronEdges; e++)
    {
        auto &edge_intersection = result.EdgeIntersections[e];

        const unsigned int edgeOriginId = polyhedronEdges(0, e);
        const unsigned int edgeEndId = polyhedronEdges(1, e);

        const Eigen::Vector3d edgeOrigin = polyhedronVertices.col(edgeOriginId);
        const Eigen::Vector3d edgeEnd = polyhedronVertices.col(edgeEndId);

        const auto &origin_intersection = result.VertexIntersections.at(edgeOriginId);
        const auto &end_intersection = result.VertexIntersections.at(edgeEndId);

        if (origin_intersection.Type == Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Unknown ||
            end_intersection.Type == Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Unknown)
            throw std::runtime_error("Unknown edge plane position");

        if (origin_intersection.Type == Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Intersection &&
            end_intersection.Type == Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Intersection)
        {
            edge_intersection.Intersection.Type = Gedim::GeometryUtilities::IntersectionSegmentPlaneResult::Types::MultipleIntersections;
        }
        else if (origin_intersection.PlanePosition == end_intersection.PlanePosition)
        {
            edge_intersection.Intersection.Type = Gedim::GeometryUtilities::IntersectionSegmentPlaneResult::Types::NoIntersection;
        }
        else
        {
            edge_intersection.Intersection =
                GeometryUtilities::IntersectionSegmentPlane(edgeOrigin, edgeEnd, planeNormal, planeOrigin);
        }

        switch (edge_intersection.Intersection.Type)
        {
        case Gedim::GeometryUtilities::IntersectionSegmentPlaneResult::Types::NoIntersection:
            continue;
        case Gedim::GeometryUtilities::IntersectionSegmentPlaneResult::Types::MultipleIntersections:
            continue;
        case Gedim::GeometryUtilities::IntersectionSegmentPlaneResult::Types::SingleIntersection: {
            switch (edge_intersection.Intersection.SingleIntersection.Type)
            {
            case Gedim::GeometryUtilities::PointSegmentPositionTypes::OnSegmentOrigin: {
                Gedim::Output::Assert(origin_intersection.Type ==
                                      Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Intersection);
            }
            break;
            case Gedim::GeometryUtilities::PointSegmentPositionTypes::OnSegmentEnd: {
                Gedim::Output::Assert(end_intersection.Type ==
                                      Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Intersection);
            }
            break;
            case Gedim::GeometryUtilities::PointSegmentPositionTypes::InsideSegment: {
                // inside edge intersection
                numberOfIntersections++;

                intersectionsList.push_back(GeometryUtilities::IntersectionPolyhedronPlaneResult::Intersection());
                intersectionCoordinates.push_back(edgeOrigin + edge_intersection.Intersection.SingleIntersection.CurvilinearCoordinate *
                                                                   (edgeEnd - edgeOrigin));
                GeometryUtilities::IntersectionPolyhedronPlaneResult::Intersection &intersection = intersectionsList.back();
                intersection.Type = GeometryUtilities::IntersectionPolyhedronPlaneResult::Intersection::Types::Edge;
                intersection.EdgeId = e;
            }
            break;
            default:
                continue;
            }
        }
        break;
        default:
            throw std::runtime_error("Unknwon intersection edge type");
        }
    }

    switch (numberOfIntersections)
    {
    case 0: {
        // no intersection found
        result.Type = IntersectionPolyhedronPlaneResult::Types::None;
    }
    break;
    case 1: {
        // one intersection found, single vertex intersection
        result.Type = IntersectionPolyhedronPlaneResult::Types::OnVertex;
        for (unsigned int v = 0; v < numPolyhedronVertices; v++)
        {
            if (result.VertexIntersections[v].Type !=
                Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Intersection)
                continue;

            result.IntersectionId = v;
        }
    }
    break;
    case 2: {
        // two intersections found, edge intersection
        result.Type = IntersectionPolyhedronPlaneResult::Types::OnEdge;
        for (unsigned int e = 0; e < numPolyhedronEdges; e++)
        {
            if (result.EdgeIntersections[e].Intersection.Type != IntersectionSegmentPlaneResult::Types::MultipleIntersections)
                continue;

            result.IntersectionId = e;
        }
    }
    break;
    default: {
        // more than two intersections found, of polyhedron face intersection, or new polygon intersection
        // check intersection on face
        int faceIntersection = -1;
        for (unsigned int f = 0; f < numPolyhedronFaces; f++)
        {
            bool faceVerticesIntersection = true;
            for (unsigned int v = 0; v < polyhedronFaces[f].cols(); v++)
            {
                if (result.VertexIntersections[polyhedronFaces[f](0, v)].Type !=
                    Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::VertexIntersection::Types::Intersection)
                {
                    faceVerticesIntersection = false;
                    break;
                }
            }

            if (!faceVerticesIntersection)
                continue;

            bool faceEdgesIntersection = true;
            for (unsigned int e = 0; e < polyhedronFaces[f].cols(); e++)
            {
                if (result.EdgeIntersections[polyhedronFaces[f](1, e)].Intersection.Type !=
                    Gedim::GeometryUtilities::IntersectionSegmentPlaneResult::Types::MultipleIntersections)
                {
                    faceEdgesIntersection = false;
                    break;
                }
            }

            Gedim::Output::Assert(faceEdgesIntersection);

            result.FaceIntersections[f].Type =
                Gedim::GeometryUtilities::IntersectionPolyhedronPlaneResult::FaceIntersection::Types::Intersection;
            faceIntersection = f;
            break;
        }

        if (faceIntersection >= 0)
        {
            // face intersection
            result.Type = IntersectionPolyhedronPlaneResult::Types::OnFace;
            result.IntersectionId = faceIntersection;
        }
        else
        {
            // inside polyhedron intersection
            result.Type = IntersectionPolyhedronPlaneResult::Types::NewPolygon;

            // create new polygon
            const unsigned int numIntersions = intersectionCoordinates.size();
            Eigen::MatrixXd convexHull3DPoints(3, numIntersions);
            unsigned int numIntersection = 0;
            for (const auto &intersection : intersectionCoordinates)
                convexHull3DPoints.col(numIntersection++) << intersection;

            Eigen::MatrixXd convexHull2DPoints =
                RotatePointsFrom3DTo2D(convexHull3DPoints, planeRotationMatrix.transpose(), planeTranslation);

            std::vector<unsigned int> convexHull = ConvexHull(convexHull2DPoints);
            Output::Assert(convexHull.size() == numIntersions);
            std::vector<GeometryUtilities::IntersectionPolyhedronPlaneResult::Intersection> intersections(intersectionsList.begin(),
                                                                                                     intersectionsList.end());

            result.Intersections.resize(numIntersions);
            result.IntersectionCoordinates.resize(3, numIntersions);

            for (unsigned int c = 0; c < numIntersions; c++)
            {
                result.Intersections[c] = intersections[convexHull[c]];
                result.IntersectionCoordinates.col(c) << convexHull3DPoints.col(convexHull[c]);
            }
        }
    }
    break;
    }

    return result;
}
// ***************************************************************************
} // namespace Gedim
