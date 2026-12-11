#ifndef HSET_H_
#define HSET_H_

#include "capd/capdlib.h"

#include <functional>

using namespace capd;

const IVector COORDINATES_BOX{interval(-1, 1), interval(-1, 1)};

const IVector LEFT_UNSTABLE_BOUNDARY{interval(-1), interval(-1, 1)};

const IVector RIGHT_UNSTABLE_BOUNDARY{interval(1), interval(-1, 1)};

struct CoordinatesBoxSetBuilder;

class CoordinatesBoxSet {
    IMatrix homeomorphismMatrix;
    IMatrix homeomorphismInverseMatrix;
    IVector center;
    IVector supportBox;
    IVector unstableBoundary[2];
    Interval scale;
    std::function<IVector(IVector)> poincareSectionEmbedding;
    std::function<IVector(IVector)> poincareSectionEmbeddingInverse;

    CoordinatesBoxSet(
        const IMatrix& homeomorphismMatrix,
        const IMatrix& homeomorphismInverseMatrix,
        const IVector& center,
        const IVector& supportBox,
        const IVector& leftUnstableBoundary,
        const IVector& rightUnstableBoundary,
        const Interval& scale,
        const std::function<IVector(IVector)>& poincareSectionEmbedding,
        const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse);

public:
    CoordinatesBoxSet(
        const IMatrix& homeomorphismMatrix,
        const IVector& center,
        const IVector& supportBox,
        const IVector& leftUnstableBoundary,
        const IVector& rightUnstableBoundary,
        const Interval& scale,
        const std::function<IVector(IVector)>& poincareSectionEmbedding,
        const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse);

    CoordinatesBoxSet(
        const IMatrix& homeomorphismMatrix,
        const IVector& center,
        const Interval& scale,
        const std::function<IVector(IVector)>& poincareSectionEmbedding,
        const std::function<IVector(IVector)>& poincareSectionEmbeddingInverse);

    explicit CoordinatesBoxSet();

    const IMatrix& getHomeomorphismMatrix() const;
    const IMatrix& getHomeomorphismInverseMatrix() const;
    const IVector& getCenter() const;
    const IVector& getSupportBox() const;
    const IVector& getLeftUnstableBoundary() const;
    const IVector& getRightUnstableBoundary() const;
    const Interval& getScale() const;

    const std::function<IVector(IVector)>&
    getPoincareSectionEmbedding() const;

    const std::function<IVector(IVector)>&
    getPoincareSectionEmbeddingInverse() const;

    IVector translateFromCoordinates(const IVector& point) const;
    IVector translateToCoordinates(const IVector& point) const;

    IVector embedOnPoincareSection(const IVector& v) const;
    IVector projectFromPoincareSection(const IVector& v) const;

    bool isHyperbolic() const;

    CoordinatesBoxSet transform(
        IPoincareMap& pm,
        IMatrix& derivativeCoordinatesBound) const;

    CoordinatesBoxSet transform(IPoincareMap& pm) const;

    bool covers(const CoordinatesBoxSet& set);

    bool checkCoveringRelation(IPoincareMap& pm, const CoordinatesBoxSet& coveredSet, CoordinatesBoxSet& imageInCoveredCoordinates) const;

    CoordinatesBoxSetBuilder toBuilder() const;
};
#endif // HSET_H_
