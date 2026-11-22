#include "project/DynamicProgramming.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

std::string buildParenthesization(
    const std::vector<std::vector<int>>& split,
    int i,
    int j) {

    // Base case: a single matrix needs no parentheses.
    if (i == j)
        return "A" + std::to_string(i);

    // Recursive case: the optimal split k divides A_i..A_j into
    // (A_i..A_k) x (A_k+1..A_j).
    int k = split[i][j];
    return "(" + buildParenthesization(split, i, k) + " x " +
           buildParenthesization(split, k + 1, j) + ")";
}

MatrixChainResult matrixChainOrder(
    const std::vector<int>& dimensions) {

    // dimensions = {p0, p1, ..., pn} describes n matrices.
    if (dimensions.size() < 2)
        throw std::invalid_argument("At least one matrix (two dimensions) is required");
    for (int d : dimensions)
        if (d <= 0)
            throw std::invalid_argument("All matrix dimensions must be positive");

    const int n = static_cast<int>(dimensions.size()) - 1;

    // 1-indexed tables: cost[i][j] = min scalar multiplications for A_i..A_j,
    // split[i][j] = index k of the best split for that subchain.
    std::vector<std::vector<long long>> cost(n + 1, std::vector<long long>(n + 1, 0));
    std::vector<std::vector<int>> split(n + 1, std::vector<int>(n + 1, 0));

    // Bottom-up: solve all chains of length 2, then 3, ..., up to n.
    for (int length = 2; length <= n; ++length) {
        for (int i = 1; i <= n - length + 1; ++i) {
            int j = i + length - 1;
            cost[i][j] = std::numeric_limits<long long>::max();

            for (int k = i; k < j; ++k) {
                long long candidate =
                    cost[i][k] + cost[k + 1][j] +
                    static_cast<long long>(dimensions[i - 1]) * dimensions[k] * dimensions[j];

                if (candidate < cost[i][j]) {
                    cost[i][j] = candidate;
                    split[i][j] = k;
                }
            }
        }
    }

    MatrixChainResult result;
    result.minimumCost = cost[1][n];
    result.parenthesization = buildParenthesization(split, 1, n);
    result.split = std::move(split);
    return result;
}

AlignmentResult globalSequenceAlignment(
    const std::string& first,
    const std::string& second,
    int matchScore,
    int mismatchScore,
    int gapScore) {

    const int m = static_cast<int>(first.size());
    const int n = static_cast<int>(second.size());

    // dp[i][j] = best score aligning first[0..i) with second[0..j).
    std::vector<std::vector<int>> dp(m + 1, std::vector<int>(n + 1, 0));

    // First column / row: aligning a prefix against the empty string
    // requires all gaps.
    for (int i = 1; i <= m; ++i)
        dp[i][0] = i * gapScore;
    for (int j = 1; j <= n; ++j)
        dp[0][j] = j * gapScore;

    // Fill the table using diagonal, vertical, and horizontal transitions.
    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            int diagonal = dp[i - 1][j - 1] +
                           (first[i - 1] == second[j - 1] ? matchScore : mismatchScore);
            int up = dp[i - 1][j] + gapScore;    // gap in second
            int left = dp[i][j - 1] + gapScore;  // gap in first
            dp[i][j] = std::max({diagonal, up, left});
        }
    }

    // Backtrack from the bottom-right cell to rebuild the alignment.
    std::string alignedFirst;
    std::string alignedSecond;
    int i = m;
    int j = n;

    while (i > 0 || j > 0) {
        if (i > 0 && j > 0 &&
            dp[i][j] == dp[i - 1][j - 1] +
                        (first[i - 1] == second[j - 1] ? matchScore : mismatchScore)) {
            alignedFirst += first[i - 1];
            alignedSecond += second[j - 1];
            --i;
            --j;
        } else if (i > 0 && dp[i][j] == dp[i - 1][j] + gapScore) {
            alignedFirst += first[i - 1];
            alignedSecond += '-';
            --i;
        } else {
            alignedFirst += '-';
            alignedSecond += second[j - 1];
            --j;
        }
    }

    std::reverse(alignedFirst.begin(), alignedFirst.end());
    std::reverse(alignedSecond.begin(), alignedSecond.end());

    return {dp[m][n], alignedFirst, alignedSecond};
}
