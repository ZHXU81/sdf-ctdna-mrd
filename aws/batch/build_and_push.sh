#!/usr/bin/env bash
# Build the container and push it to Amazon ECR.
#   AWS_REGION=us-east-1 bash aws/batch/build_and_push.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
REGION=${AWS_REGION:-us-east-1}
REPO_NAME=${REPO_NAME:-sdfmrd}
TAG=${TAG:-latest}
ACCOUNT=$(aws sts get-caller-identity --query Account --output text)
URI=$ACCOUNT.dkr.ecr.$REGION.amazonaws.com/$REPO_NAME

aws ecr describe-repositories --region "$REGION" --repository-names "$REPO_NAME" >/dev/null 2>&1 \
  || aws ecr create-repository --region "$REGION" --repository-name "$REPO_NAME" >/dev/null
aws ecr get-login-password --region "$REGION" | docker login --username AWS --password-stdin "$ACCOUNT.dkr.ecr.$REGION.amazonaws.com"
docker build --platform linux/amd64 -f aws/batch/Dockerfile -t "$URI:$TAG" .
docker push "$URI:$TAG"
echo "Image: $URI:$TAG  (put this in aws/batch/job-definition.json)"
