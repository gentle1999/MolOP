"""Keep the coordinate frame's single comment in sync with the shared comments."""

from typing import ClassVar, cast

from pydantic import Field, model_validator
from typing_extensions import Self

from molop.io.base_models.ChemFileFrame import BaseCoordsFrame
from molop.io.base_models.DataClasses import Comment


class CoordinateCommentMixin:
    _comment_format: ClassVar[str]
    comment: str = Field(default="", description="comment")

    @model_validator(mode="after")
    def sync_common_comments(self) -> Self:
        comments = cast(BaseCoordsFrame, self).comments
        if self.comment:
            comments.ensure(Comment(text=self.comment, source_format=self._comment_format))
        elif common_comment := comments.first_text(kind="comment"):
            self.comment = common_comment
        return self
